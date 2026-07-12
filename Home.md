![intronIC_logo](https://user-images.githubusercontent.com/6827531/82829967-62872480-9e69-11ea-94e9-fa7306c7df1b.png)

# intronIC (intron <ins>I</ins>nterrogator and <ins>C</ins>lassifier)

**Version 3.0.0**: a cross-species U12-type/U2-type classifier built from a raw-feature RBF-SVM motif ensemble plus a single output-level species adjudicator

`intronIC` is a bioinformatics tool for extracting and classifying intron sequences as **U12-type (minor)** or **U2-type (major)** using a support vector machine trained on position-weight matrix scores.

---

## Features

- **Raw-feature RBF SVM motif ensemble**: a single calibrated ensemble (42 sub-models / 210 sub-estimators; RBF C=200, γ=0.001, isotonic) scores each intron's **background-corrected raw** 5′SS / branch-point / 3′SS motif log-odds plus branch-point geometry, yielding [`P_motif`](Glossary#p_motif): a **species-agnostic, Platt-calibrated** U12-type motif probability (0–1). No per-species z-normalization.
- **Output-level species adjudicator**: all per-species adaptation lives in one post-scoring layer. A per-species [`z_excess`](Glossary#z_excess) count statistic (plus a per-genome strength gate) assigns each genome a [`motif_category`](Glossary#motif_category) ∈ {`DETECTED`, `INCONCLUSIVE`, `NOT_DETECTED`, `UNASSESSABLE`}. Only `NOT_DETECTED` suppresses calls.
- **Species-specific background correction**: corrects the U2-type PWMs against the target genome's own nucleotide composition so raw motif log-odds stay comparable across eukaryotic diversity (on by default; see [Technical Details](Technical-algorithm#species-specific-background-correction))
- **Pretrained model** for cross-species analysis, with no per-species retraining or recalibration required
- **Streaming mode** keeps peak memory roughly half of in-memory mode, with results identical to in-memory (see [Memory and performance](Technical-algorithm#memory-and-performance))
- **Parallel processing** (`-p`)
- **YAML configuration** for reproducible analysis pipelines
- **Per-intron metadata**: phase, position, parent gene/transcript

## Quick Links

**[Quick Start](Quick-start)**: Installation and first run
**[Overview](Overview)**: Algorithm and classification basics
**[Output Files](Output-files)**: Understanding results
**[Full Usage Info](Usage-info)**: Complete CLI reference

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