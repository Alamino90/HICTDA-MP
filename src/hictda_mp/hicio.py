# SPDX-License-Identifier: Apache-2.0
"""Safe loading of intrachromosomal windows from .hic files."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import urllib.request
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

MAX_BINS = 1500
NORMS = ("KR", "VC", "VC_SQRT", "SCALE", "NONE")


class HicError(RuntimeError):
    """A problem the user can fix."""


@dataclass
class Window:
    contacts: np.ndarray
    res: int
    chrom: str = "NA"
    start_bin: int = 0
    norm: str = "NONE"
    source: str = "array"
    notes: tuple = ()


def _run_worker(job, suffix, timeout):
    code = Path(__file__).with_name("_worker.py").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "result" + suffix)
        try:
            p = subprocess.run([sys.executable, "-c", code, json.dumps({**job, "out": out})],
                               capture_output=True, text=True, errors="replace", timeout=timeout)
        except subprocess.TimeoutExpired:
            raise HicError(f"No data within {timeout} s. Try a local copy of the file.") from None
        log = (p.stdout + p.stderr).strip()
        if "did not contain" in log:
            raise HicError(f"No '{job['norm']}' normalization for this chromosome/resolution.")
        if p.returncode != 0 or not os.path.exists(out):
            last = log.splitlines()[-1] if log else f"exit code {p.returncode}"
            raise HicError(f"Could not read the .hic data ({last}).")
        if suffix == ".npy":
            return np.load(out)
        with open(out) as f:
            return json.load(f)


def _check_source(src):
    try:
        if src.startswith(("http://", "https://")):
            req = urllib.request.Request(src, headers={"Range": "bytes=0-3", "User-Agent": "hictda-mp"})
            with urllib.request.urlopen(req, timeout=60) as r:
                head = r.read(4)
        else:
            with open(src, "rb") as f:
                head = f.read(4)
    except Exception as e:
        raise HicError(f"Cannot open '{src}': {e}") from e
    if head[:3] != b"HIC":
        raise HicError(f"'{src}' is not a .hic file (.cool/.mcool are not supported).")


@lru_cache(maxsize=8)
def file_info(hic, timeout=600):
    _check_source(hic)
    return _run_worker(dict(task="info", hic=hic), ".json", timeout)


def load_window(hic, chrom, start_mb, length_mb, res, norm="KR", timeout=600):
    if norm not in NORMS:
        raise HicError(f"norm must be one of {NORMS}")
    hic, res = str(hic), int(res)
    info, notes = file_info(hic, timeout), []
    short = lambda s: str(s).lower().removeprefix("chr")
    names = {short(n): n for n in info["chroms"] if n.lower() != "all"}
    if short(chrom) not in names:
        raise HicError(f"Chromosome '{chrom}' not found. Available: {', '.join(names.values())}")
    name = names[short(chrom)]
    if res not in info["res"]:
        raise HicError(f"No {res} bp data. Available: {sorted(info['res'])}")
    total = info["chroms"][name] // res + 1
    nb = int(round(length_mb * 1e6 / res))
    if nb > total:
        nb = total
        notes.append("Window is longer than the chromosome: using the whole chromosome.")
    if not 10 <= nb <= MAX_BINS:
        raise HicError(f"The window holds {nb} bins; it must hold 10 to {MAX_BINS}.")
    b0 = max(int(round(start_mb * 1e6 / res)), 0)
    if b0 + nb > total:
        b0 = total - nb
        notes.append(f"Window moved to start at {b0 * res / 1e6:.2f} Mb (chromosome end).")
    raw = _run_worker(dict(task="matrix", hic=hic, chrom=name, norm=norm, res=res, g0=b0 * res,
                           g1=(b0 + nb) * res - 1), ".npy", timeout)

    def fit(a):
        M = np.zeros((nb, nb))
        r, s = min(nb, a.shape[0]), min(nb, a.shape[1])
        M[:r, :s] = a[:r, :s]
        return np.nan_to_num(M, nan=0.0, posinf=0.0, neginf=0.0)

    contacts = fit(raw)
    if not (contacts > 0).any():
        raise HicError("No contacts in this window (centromere or unmapped region?).")
    return Window(contacts, res, name, b0, norm, hic, tuple(notes))
