![intronIC_logo](https://user-images.githubusercontent.com/6827531/82829967-62872480-9e69-11ea-94e9-fa7306c7df1b.png)

# intronIC (intron <ins>I</ins>nterrogator and <ins>C</ins>lassifier)

**Version 2.4** — multi-species default classifier with Bayesian score adjustment

`intronIC` is a bioinformatics tool for extracting and classifying intron sequences as **U12-type (minor)** or **U2-type (major)** using a support vector machine trained on position-weight matrix scores.

---

## Key Features

- **6D RBF SVM classifier** trained on multi-species reference data (v2.4 default), with a 126-model ensemble (3 seeds × 42 sub-models) and probability scores (0-100%)
- **Bayesian score adjustment** combining species-level valley prior with per-intron ensemble agreement
- **Species-specific background correction** as an inference-time robustness layer for out-of-distribution species composition (still on by default; see [Technical Details](Technical-algorithm#species-specific-background-correction))
- **Pretrained models** for immediate cross-species analysis
- **Streaming mode** keeps peak memory roughly half of in-memory mode (~5 GB vs ~10 GB on full human at `-p 6`); both modes produce bit-identical results since v2.4
- **Parallel processing** for improved performance
- **YAML configuration** for reproducible analysis pipelines
- **Comprehensive metadata** including phase, position, parent gene/transcript

## Quick Links

**[Quick Start](Quick-start)** — Installation and first run
**[Overview](Overview)** — Algorithm and classification basics
**[Output Files](Output-files)** — Understanding results
**[Full Usage Info](Usage-info)** — Complete CLI reference

---

## Documentation

* [Overview](Overview) — Classification approach and basic usage
* [Quick start](Quick-start) — Installation and testing
* [Technical Details](Technical-algorithm) — Algorithm and data flow
* [Data filtering notes](Data-filtering-notes) — Filtering criteria and tags
* [Output files](Output-files) — File formats and columns
* [Training data and PWMs](Training-data-and-PWMs) — Reference data and matrices
* [Example usage](Example-usage) — Common use cases
* [Full usage info](Usage-info) — Complete argument reference
* [About](About) — Background and motivation

---

## Citation

If you use `intronIC` in your research, please cite:

> Moyer DC, Larue GE, Hershberger CE, Roy SW, Padgett RA. (2020) Comprehensive database and evolutionary dynamics of U12-type introns. *Nucleic Acids Research* 48(13):7066–7078. [doi:10.1093/nar/gkaa464](https://doi.org/10.1093/nar/gkaa464)