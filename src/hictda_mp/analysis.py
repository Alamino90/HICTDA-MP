# SPDX-License-Identifier: Apache-2.0
"""Run one analysis. A Result carries its own settings, so exports cannot go stale."""
from __future__ import annotations

import csv
import hashlib
import json
import re
from dataclasses import asdict, dataclass
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from urllib.parse import urlparse

import numpy as np

from . import core
from ._meta import TITLE, __version__


@dataclass(frozen=True)
class Config:
    mode: str = "inverse"          # inverse | linear
    k: int = 8
    keep: float = 0.8
    max_distance_q: float = 0.3
    min_log_ratio: float = 0.2     # H1/H2 noise cutoff in inverse mode (heuristic)
    min_fraction: float = 0.02     # cutoff as a fraction of max distance (H0, linear mode)
    h2: bool = False
    h2_max_bins: int = 300
    levels: int = 10
    n_deltas: int = 120

    def __post_init__(self):
        checks = [self.mode in core.MODES, self.k >= 1, 0 < self.keep <= 1,
                  0 < self.max_distance_q <= 1, self.min_log_ratio >= 0, self.min_fraction >= 0,
                  self.h2_max_bins >= 3, self.levels >= 2, self.n_deltas >= 2]
        if not all(checks):
            raise ValueError(f"Invalid setting in {self}")


def _clean(a):
    a = np.clip(np.nan_to_num(np.asarray(a, float), nan=0.0, posinf=0.0, neginf=0.0), 0, None)
    if a.ndim != 2 or a.shape[0] != a.shape[1]:
        raise ValueError("The matrix must be square.")
    return np.maximum(a, a.T)


def _safe(text):
    return re.sub(r"[^A-Za-z0-9.-]+", "-", text).strip("-") or "sample"


def _version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return "unknown"


@dataclass
class Result:
    config: Config
    info: dict              # everything needed to identify this run
    bins: np.ndarray        # positions (within the window) of usable bins
    contacts: np.ndarray
    codensity: np.ndarray
    thresh: float
    deltas: np.ndarray
    fracs: np.ndarray
    surface: np.ndarray     # (H0..H2, keep, delta); NaN = not computed
    by_keep: list           # (dgms, h2_status) per keep level
    selected: tuple         # (idx, rho, dgms, h2_status)
    degree: tuple           # (idx, dgms, h2_status)
    D: np.ndarray

    def cutoff(self, dim):
        """(value, is_log) used to call a bar of this dimension significant."""
        if dim >= 1 and self.config.mode in core.LOG_MODES:
            return self.config.min_log_ratio, True
        return self.config.min_fraction * self.thresh, False

    def stats(self, dgms, dim):
        value, log = self.cutoff(dim)
        return core.diagram_stats(dgms[dim], self.thresh, value, log)

    def descriptors(self):
        out = {}
        for p in (1, 2):
            H = self.surface[p]
            if not np.isfinite(H).any():
                continue
            i, j = np.unravel_index(np.nanargmax(H), H.shape)
            out.update({f"h{p}_mean": float(np.nanmean(H)), f"h{p}_peak": int(H[i, j]),
                        f"h{p}_peak_keep": float(self.fracs[i]),
                        f"h{p}_peak_delta": float(self.deltas[j])})
        return out

    def summary(self):
        s = self.stats(self.selected[2], 1)
        lines = [f"{len(self.bins)} usable bins; max distance {self.thresh:.4g}",
                 f"H1 (keep {self.config.keep:.0%}): {s['n_sig']} of {s['n_total']} bars pass the cutoff",
                 f"H2 status: {self.selected[3]}"]
        return "\n".join(lines + self.info["notes"])

    def stem(self):
        i = self.info
        src = i["source"]
        path = urlparse(src).path if src.startswith(("http://", "https://")) else src
        ident = {k: i[k] for k in ("source", "chrom", "norm", "resolution_bp", "start_bin",
                                   "bins", "data_sha256")}
        ident["config"] = asdict(self.config)
        digest = hashlib.sha256(json.dumps(ident, sort_keys=True).encode()).hexdigest()[:8]
        return (f"{_safe(Path(path).stem)}_chr{_safe(i['chrom'].removeprefix('chr'))}_"
                f"{i['start_bin'] * i['resolution_bp'] / 1e6:.3f}Mb_"
                f"{i['bins']}x{i['resolution_bp'] / 1000:g}kb_{i['norm']}_{self.config.mode}_"
                f"q{self.config.max_distance_q:g}_{digest}")

    def save(self, outdir="."):
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        base = str(out / self.stem())
        record = {**self.info, "config": asdict(self.config), "max_distance": self.thresh,
                  "descriptors": self.descriptors()}
        paths = [base + "_descriptors.npz", base + "_bars.csv", base + "_settings.json"]

        def per_keep(dim, field):
            return np.array([self.stats(d, dim)[field] if dim < 2 or st == "ok" else np.nan
                             for d, st in self.by_keep], float)

        arrays = {f"h{p}_{f}": per_keep(p, k) for p in (1, 2)
                  for f, k in (("total", "n_total"), ("sig", "n_sig"), ("entropy", "entropy"))}
        for f in ("n_total", "n_sig", "entropy"):
            arrays["degree_" + f] = np.array(
                [self.stats(self.degree[1], p)[f] if p < 2 or self.degree[2] == "ok" else np.nan
                 for p in range(3)], float)
        np.savez(paths[0], surface=self.surface, fracs=self.fracs, deltas=self.deltas,
                 window_bins=self.bins, codensity=self.codensity,
                 settings=np.array(json.dumps(record)), **arrays)

        runs = [(f"rips_keep{self.config.keep:g}", self.selected[2], self.selected[3]),
                ("rips_all", *self.by_keep[-1]), ("degree_rips", self.degree[1], self.degree[2])]
        with open(paths[1], "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["filtration", "dim", "birth", "death", "length", "length_unit",
                        "alive_at_max", "above_cutoff"])
            for name, dgms, st in runs:
                for p in range(3 if st == "ok" else 2):
                    value, log = self.cutoff(p)
                    for (b, d), L in zip(dgms[p], core.bar_lengths(dgms[p], self.thresh, log)):
                        w.writerow([name, p, f"{b:.6g}", f"{d:.6g}", f"{L:.6g}",
                                    "log(death/birth)" if log else "distance",
                                    int(np.isinf(d)), int(L >= value)])
        with open(paths[2], "w") as f:
            json.dump(record, f, indent=2)
        return paths


def analyze(window, config=None):
    """Window of contacts -> Result (Hilbert surface, chosen slice, Degree-Rips)."""
    cfg = config or Config()
    contacts = _clean(window.contacts)
    notes = list(window.notes)
    digest = hashlib.sha256(contacts.tobytes())
    nb = len(contacts)
    bins = np.where((contacts - np.diag(np.diag(contacts))).sum(1) > 0)[0]
    if len(bins) < 10:
        raise ValueError(f"Only {len(bins)} bins have contacts; at least 10 are needed.")
    sub = np.ix_(bins, bins)
    contacts = contacts[sub]
    D = core.contact_to_distance(contacts, cfg.mode)
    thresh, capped = core.max_scale(D, contacts, cfg.max_distance_q)
    if thresh <= 0:
        raise ValueError("Max distance is 0; increase max_distance_q.")
    k = min(cfg.k, len(bins) - 1)
    c = core.codensity(D, k)
    if len(bins) < nb:
        notes.append(f"{nb - len(bins)} of {nb} bins have no usable contacts and were left out.")
    if capped:
        notes.append("Sparse data: max distance limited to the largest observed contact distance.")

    maxdim = 2 if cfg.h2 else 1
    deltas = core.delta_grid(D, thresh, cfg.mode, cfg.n_deltas)
    fracs = np.linspace(0.3, 1.0, cfg.levels)
    surface = np.full((3, cfg.levels, cfg.n_deltas), np.nan)
    by_keep = []
    for i, f in enumerate(fracs):
        _, _, dgms, st = core.slice_ph(D, c, f, thresh, maxdim, cfg.h2_max_bins)
        for p in range(3 if st == "ok" else 2):
            surface[p, i] = core.betti_curve(dgms[p], deltas)
        by_keep.append((dgms, st))

    info = dict(title=TITLE, package_version=__version__, source=window.source, chrom=window.chrom,
                norm=window.norm, resolution_bp=window.res, start_bin=window.start_bin, bins=nb,
                usable_bins=len(bins), k_used=k, data_sha256=digest.hexdigest(), notes=notes,
                versions={p: _version(p) for p in ("numpy", "ripser", "hic-straw")})
    return Result(cfg, info, bins, contacts, c, thresh, deltas, fracs, surface, by_keep,
                  core.slice_ph(D, c, cfg.keep, thresh, maxdim, cfg.h2_max_bins),
                  core.degree_rips_ph(D, c, thresh, maxdim, cfg.h2_max_bins), D)
