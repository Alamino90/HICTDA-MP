# SPDX-License-Identifier: Apache-2.0
import argparse
import sys
from dataclasses import fields

import numpy as np

from ._meta import TITLE, __version__
from .analysis import Config, analyze
from .core import self_check
from .hicio import HicError, Window, load_window


def main(argv=None):
    p = argparse.ArgumentParser(prog="hictda-mp", description=TITLE)
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("--self-check", action="store_true")
    src = p.add_mutually_exclusive_group()
    src.add_argument("--hic", help=".hic path or URL")
    src.add_argument("--matrix", help="square contact matrix saved with numpy (.npy)")
    p.add_argument("--chrom", default="4")
    p.add_argument("--start-mb", type=float, default=0.0)
    p.add_argument("--length-mb", type=float, default=20.0)
    p.add_argument("--res", type=int, default=50000)
    p.add_argument("--norm", default="KR")
    p.add_argument("--out", default="results")
    p.add_argument("--plot", action="store_true", help="also save a PNG overview")
    for f in fields(Config):
        flag = "--" + f.name.replace("_", "-")
        if f.type in (bool, "bool"):
            p.add_argument(flag, action="store_true")
        else:
            kind = {"int": int, "float": float, "str": str}[getattr(f.type, "__name__", f.type)]
            p.add_argument(flag, type=kind, default=f.default)
    a = p.parse_args(argv)
    try:
        if a.self_check:
            self_check()
            print("Self-check passed.")
            return 0
        cfg = Config(**{f.name: getattr(a, f.name) for f in fields(Config)})
        if a.hic:
            window = load_window(a.hic, a.chrom, a.start_mb, a.length_mb, a.res, a.norm)
        elif a.matrix:
            window = Window(np.load(a.matrix), a.res, source=a.matrix)
        else:
            p.error("give --hic or --matrix")
        result = analyze(window, cfg)
        print(result.summary())
        paths = result.save(a.out)
        if a.plot:
            import matplotlib
            matplotlib.use("Agg")
            from .plots import figure
            paths.append(str(paths[0]).replace("_descriptors.npz", ".png"))
            figure(result).savefig(paths[-1], dpi=120)
        print("\n".join("Saved " + str(x) for x in paths))
        return 0
    except (HicError, ValueError, OSError) as e:
        print("Error:", e, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
