# HICTDA-MP: Multiparameter Persistent Homology Descriptors of Hi-C Chromatin Contact Data

Turns a window of Hi-C contacts into distances and describes its shape across two parameters:
distance (delta) and the fraction of densest bins kept. **Read [LIMITATIONS.md](LIMITATIONS.md) first.** Full instructions: [user guide](docs/USER_GUIDE.md).

## Install (Python 3.9+)

    pip install "./hictda-mp-0.1.0.zip[ui]"
    hictda-mp --self-check

## Use

Command line:

    hictda-mp --hic sample.hic --chrom 4 --start-mb 170 --length-mb 20 --res 50000 --plot

Python:

    from hictda_mp import load_window, analyze, Config
    window = load_window("sample.hic", "4", 170, 20, 50000, norm="KR")
    result = analyze(window, Config())
    print(result.summary())
    result.save("results")

Notebook or Colab: see `notebooks/quickstart.ipynb`.

## Examples and Ease of Implementation

Several practical, ready-to-run examples have been added to make HICTDA-MP straightforward to implement, even for users with limited experience.

## Outputs

| file | content |
|---|---|
| `*_descriptors.npz` | `surface` (H0 to H2, by keep and delta), `fracs`, `deltas`, per-keep and Degree-Rips summaries, `codensity`, `window_bins`, `settings` |
| `*_bars.csv` | every bar: chosen keep, all bins and Degree-Rips |
| `*_settings.json` | input, data hash, settings, versions, notes |

Genomic position of a usable bin: `(start_bin + window_bins) * resolution_bp`.

## Author

Alamin Mustafa<sup>1</sup> (January 2027)

<sup>1</sup>MBBS, Faculty of Medicine, Al-Neelain University, Khartoum, Sudan. ORCID: 0000-0003-1129-6284

## License

Apache License 2.0. Alamin Mustafa

## Citation

A research paper describing the methodology and applications of HICTDA-MP is forthcoming. Its full bibliographic reference and DOI will be added to this repository once available. Please check back for citation updates. In the meantime, please cite and acknowledge this repository when using HICTDA-MP in your research.


