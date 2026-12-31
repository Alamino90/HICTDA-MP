# SPDX-License-Identifier: Apache-2.0
"""Small control panel for Jupyter / Colab:  control_panel("file.hic", chrom="4")"""
from functools import lru_cache

from . import plots
from .analysis import Config, analyze
from .hicio import HicError, file_info, load_window


def control_panel(hic, chrom="4", norm="KR", outdir="results"):
    import ipywidgets as W
    import matplotlib.pyplot as plt
    from IPython.display import display

    res_opts = [r for r in sorted(file_info(hic)["res"]) if 5000 <= r <= 1_000_000]
    kw = dict(style={"description_width": "120px"})
    c = dict(
        start_mb=W.BoundedFloatText(value=170, min=0, max=10000, description="Start (Mb)", **kw),
        length_mb=W.BoundedFloatText(value=20, min=0.1, max=10000, description="Length (Mb)", **kw),
        res=W.Dropdown(options=res_opts, value=50000 if 50000 in res_opts else res_opts[0],
                       description="Resolution (bp)", **kw),
        mode=W.Dropdown(options=["inverse", "linear"], description="Distance rule", **kw),
        k=W.IntSlider(value=8, min=1, max=40, description="Neighbours k", **kw),
        keep=W.FloatSlider(value=0.8, min=0.3, max=1, step=0.05, description="Keep densest", **kw),
        max_distance_q=W.FloatSlider(value=0.3, min=0.05, max=1, step=0.05,
                                     description="Max distance", **kw),
        min_log_ratio=W.FloatSlider(value=0.2, min=0, max=1, step=0.05,
                                    description="Cutoff (log)", **kw),
        h2=W.Checkbox(value=False, description="Cavities H2 (slow)"),
    )
    run, save = W.Button(description="Run", button_style="primary"), W.Button(description="Save")
    out, last = W.Output(), {}
    load = lru_cache(maxsize=4)(lambda a, b, r: load_window(hic, chrom, a, b, r, norm))

    def on_run(_):
        with out:
            out.clear_output(wait=True)
            last.clear()
            try:
                v = {n: w.value for n, w in c.items()}
                window = load(v.pop("start_mb"), v.pop("length_mb"), v.pop("res"))
                last["result"] = r = analyze(window, Config(**v))
                print(r.summary())
                plots.figure(r)
                plt.show()
            except (HicError, ValueError, MemoryError) as e:
                print("Problem:", e)

    def on_save(_):
        with out:
            if "result" not in last:
                print("Press Run first.")
                return
            for path in last["result"].save(outdir):
                print("Saved", path)
                try:
                    from google.colab import files
                    files.download(path)
                except ImportError:
                    pass

    run.on_click(on_run)
    save.on_click(on_save)
    display(W.VBox([*c.values(), W.HBox([run, save]), out]))
