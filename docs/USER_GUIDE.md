# HICTDA-MP user guide (0.1.0)

## What it does
1. Loads one window of a chromosome from a `.hic` file.
2. Turns contacts into distances: `1 / (contacts + 1e-5)`.
3. Scores each bin by **codensity**, the distance to its k-th nearest bin (low = crowded).
4. Computes persistent homology over two parameters: distance (delta) and the fraction of
   densest bins kept (keep).

## Install
Needs Python 3.9 or later. From the package folder:

    pip install ".[ui]"
    hictda-mp --self-check

## Quick start
Command line:

    hictda-mp --hic sample.hic --chrom 4 --start-mb 170 --length-mb 20 --res 50000 --plot

Python:

```python
from hictda_mp import load_window, analyze, Config

window = load_window("sample.hic", "4", 170, 20, 50000, norm="KR")
result = analyze(window, Config(k=8, keep=0.8))
print(result.summary())
result.save("results")
```

Your own matrix: `analyze(Window(contacts, res=50000))`, with `Window` imported from `hictda_mp`
and `contacts` a square NumPy array. On the command line, use `--matrix contacts.npy`.

Colab: upload the zip and run `notebooks/quickstart.ipynb`.

## Settings
On the command line, write `_` as `-` (for example `--max-distance-q`).

| setting | default | meaning |
|---|---|---|
| `mode` | `inverse` | distance rule; `linear` is the alternative |
| `k` | 8 | neighbors used for codensity |
| `keep` | 0.8 | fraction of densest bins in the chosen slice |
| `max_distance_q` | 0.3 | quantile of distances that limits connections |
| `min_log_ratio` | 0.2 | noise cutoff for H1 and H2 (inverse mode) |
| `min_fraction` | 0.02 | noise cutoff as a fraction of max distance (H0, linear mode) |
| `h2` | off | also compute cavities (slow) |
| `h2_max_bins` | 300 | skip H2 above this number of bins |
| `levels` | 10 | keep levels in the surface, from 0.3 to 1.0 |
| `n_deltas` | 120 | distance steps in the surface |

Loading options: `chrom`, `start_mb`, `length_mb`, `res` (bp) and `norm`
(`KR`, `VC`, `VC_SQRT`, `SCALE`, `NONE`). Command line only: `--out` and `--plot`.

## Outputs
- `*_descriptors.npz`: `surface[p, i, j]` is the number of H_p features at `fracs[i]` and
  `deltas[j]` (NaN = not computed). Also `codensity`, `window_bins`, `h1_*` and `h2_*` per keep
  level, `degree_*` for H0 to H2, and `settings`.
- `*_bars.csv`: one row per bar, for the chosen keep, all bins and Degree-Rips.
- `*_settings.json`: input, data hash, settings, versions, notes and summary values.

## Reading results
- **H0** = clusters, **H1** = cycles, **H2** = cavities.
- A bar starts (birth) and ends (death) at a distance. In inverse mode, H1 and H2 length is
  `log(death/birth)`; otherwise it is `death - birth`.
- **Degree-Rips**: each bin enters at its own codensity, so `keep` is not used.
- A cycle is not proof of a chromatin loop. See [LIMITATIONS.md](../LIMITATIONS.md).
- Compare samples only with identical settings and similar sequencing depth.

## Troubleshooting
| problem | what to do |
|---|---|
| `curl/curl.h` missing during install | Ubuntu: `sudo apt-get install libcurl4-openssl-dev` |
| `hic-straw` will not build | try `conda install -c conda-forge -c bioconda hic-straw` |
| Windows install fails | use Colab or WSL |
| no `KR` normalization | try `VC_SQRT`, `SCALE` or `NONE` |
| window holds too few or too many bins | keep it between 10 and 1500 bins |
| no contacts in this window | move the window |
| `H2 status: skipped` | use fewer bins, or raise `h2_max_bins` (more memory) |

## Citation and license
Alamin Mustafa. See `CITATION.cff`. Apache License 2.0.
