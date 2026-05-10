# Overview

`intronIC` is a modular tool for intron extraction and U12-type/U2-type classification. It has two primary uses:

1. **Classification mode**: Score all annotated introns against expectations for U12-type introns, and classify introns as either U2- or U12-type using a 126-model RBF SVM ensemble (v2.4 default) trained on 6 sequence-derived features.
2. **Extraction mode**: Retrieve all annotated intron sequences and associated metadata (using `intronIC extract`).

intronIC supports multiple input modes:
- Genome + annotation (GFF3/GTF) for comprehensive analysis
- Genome + BED file for coordinate-based extraction
- Pre-extracted sequences (`.iic` format) for classification-only runs

## Scientific Background

### Minor vs Major Spliceosomes

Eukaryotic pre-mRNA splicing is catalyzed by two distinct spliceosomes:

**Major (U2-dependent) spliceosome** — Splices ~99.5% of introns
- Recognizes GT-AG (most common) or GC-AG terminal dinucleotides
- Uses U1, U2, U4, U5, U6 snRNPs
- Branch point consensus: loose, A within ~18-40 nt of 3'SS

**Minor (U12-dependent) spliceosome** — Splices ~0.5% of introns
- Recognizes both AT-AC (~25%) and GT-AG (~75%) terminal dinucleotides
- Uses U11, U12, U4atac, U6atac, U5 snRNPs
- Branch point consensus: highly conserved TCCTTAAC motif, typically 10-15 nt from 3'SS (median ~13 nt)

Despite their rarity, U12-type introns are functionally important and evolutionarily conserved across most eukaryotic lineages. Their loss has been documented in several lineages including *C. elegans*, certain fungi, and some protists ([Alioto 2007](https://doi.org/10.1093/nar/gkl842); [Larue & Roy 2023](https://doi.org/10.1093/nar/gkad797)).

### Classification basics

intronIC assigns each intron a binary classification (`u12` or `u2`) based on the raw SVM decision boundary, and an **adjusted probability score** (0-100%) that incorporates species-level population evidence and per-intron ensemble agreement. Introns with adjusted scores above the threshold (default 90%) are considered high-confidence U12-type calls. The `rel_score` column in the output equals `adjusted_score - threshold`, so positive values indicate confident U12-type calls.

One useful sanity check is to examine the `plot.scatter.iic.png` and `plot.hex.iic.png` figures for clear separation between putative intron types.

For example, here is the score scatter plot for introns in human (each point is an intron, and the x and y axes are the z-scores for the 5'SS and BPS motifs, respectively), with introns classified as U12-type at probability >90% in green:

<p align="center">
  <img src="images/homo_sapiens.cds.example.plot.scatter.iic.png" width="500" />
</p>

Here are the same kinds of plots for species with significant (_D. melanogaster_) and complete (_C. elegans_) minor intron loss:

| _D. melanogaster_ | _C. elegans_ |
|:---:|:---:|
| <img src="images/drosophila_melanogaster.cds.example.plot.scatter.iic.png" width="400" /> | <img src="images/caenorhabditis_elegans.cds.example.plot.scatter.iic.png" width="400" /> |

The _C. elegans_ plot highlights the presence of a handful of spuriously U12-like introns (red)—previously described in the literature—whose separation from the main cluster of introns is much less clear than in the case of the true positives in _D. melanogaster_.

### Classification method

intronIC uses a five-stage pipeline:

1. **PWM Scoring** — Score three key regions against position-weight matrices:
   - **5' splice site (donor)**: -3 to +9 relative to intron start
   - **Branch point**: Search window -55 to -5 from 3'SS
   - **3' splice site (acceptor)**: -6 to +4 relative to intron end

2. **Background Correction** — Blend species-specific nucleotide frequencies into U2-type denominator PWMs to correct composition bias (see [Technical Details](Technical-algorithm#species-specific-background-correction))

3. **Normalization** — Convert raw scores to z-scores using robust scaling (median/IQR)

4. **SVM Classification** — 126-model RBF SVM ensemble (3 random seeds × 42 sub-models) on 6 features (3 z-scores + support2 + bp_offset + bp_scan_confidence) outputs probability scores (0-100%)

5. **Score Adjustment** — Adjust probabilities using species-level valley prior and per-intron ensemble agreement (see [Technical Details](Technical-algorithm#score-adjustment))

For more details on the algorithm, including normalization, feature augmentation, and the pretrained model architecture, see the [Technical Details](Technical-algorithm) page.

### Intron scoring applies to unique introns only

Importantly, by default `intronIC` _only processes introns with unique coordinates from the longest annotated isoform for each gene_ (though this behavior is adjustable). Therefore, the same intron from multiple isoforms will only be included once, and named based upon the longest isoform. See [Training data and PWMs](Training-data-and-PWMs) and [Data filtering notes](Data-filtering-notes) for additional caveats.

### Brief method summary

`intronIC` should be able to process most annotations (even kinda crappy ones) provided they roughly adhere to [GFF3/GTF](https://en.wikipedia.org/wiki/General_feature_format) formatting standards, and produce a set of output files described in detail on the [Output files](Output-files) page. In order to work with `intronIC`, the annotation file must have parent information in the last column, such that all features (`CDS` or `exon`) from the same transcript/gene can be associated with one another. Beyond that requirement, the parser should be fairly flexible.

At a high level, `intronIC` works by aggregating all of the CDS/exon sequences under their parent transcripts and/or genes based on the parent-child relationships given by the last column in the annotation file. `CDS` features are used preferentially, as they allow intron phase to be determined, but `exon` features are also used in cases where they define unique introns (unless run with `-f cds`).

Then, assuming the classification mode is being used, it will score the introns against configurable position-weight matrices and classify them using a pretrained SVM model (as of v2.4, trained on multi-species reference data spanning eukaryotic diversity, with intron-type labels assigned by orthology-based comparative genomic analysis across species). The output includes intron sequences, metadata, and classification information. For specialized use cases, users can also train custom models using the `train` subcommand.

### Basic usage

A typical default scoring run uses both `CDS` and `exon` features to define introns, includes introns with non-canonical splice boundaries, and uses the built-in pretrained model:

```bash
intronIC -g {genome} -a {annotation} -n {binomial_name}
```

For the sample data:

```bash
intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens
```

### Advanced features

intronIC v2 includes several advanced capabilities:

- **YAML configuration files** for managing complex parameter sets (see [Example usage](Example-usage#using-configuration-files))
- **Pretrained models** with adaptive normalization for cross-species classification
- **Bayesian score adjustment** for species-level false positive suppression
- **Species-specific U2-type background correction** for cross-species composition bias
- **Ensemble training** with cross-validation for robust model building (`--n-models`)
- **Parallel processing** for improved performance (`-p`)
- **Streaming mode** (enabled by default) for roughly half the peak memory of `--in-memory` mode, with bit-identical classifications

#### Streaming mode (default)

Streaming mode is the default. It writes intron sequences to temporary on-disk storage during extraction and keeps only scoring motifs in memory; the full pipeline (extraction, BG correction, adaptive normalizer fit, classification) parallelizes per-contig. Both `--streaming` and `--in-memory` produce **bit-identical** classifications since v2.4 — the choice is purely a memory tradeoff. Reference run on full human GRCh38 + Ensembl 104 with `-p 6`:

| Mode | Wall time | Peak RSS |
| --- | --- | --- |
| `--streaming` (default) | ~16 min | ~5.4 GB |
| `--in-memory` | ~15 min | ~10.1 GB |

```bash
# Human genome with streaming (default)
intronIC -g GRCh38.fa.gz -a gencode.gff3.gz -n homo_sapiens -p 8
```

To disable streaming mode, pass `--in-memory`. In-memory is also the path used internally by `-q` (sequence input) and `-b` (BED input) modes.

See [Quick start](Quick-start) for further instructions on getting set up and checking your installation on test data.
