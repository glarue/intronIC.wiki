# Overview

`intronIC` is a modular tool for intron extraction and U12/U2 classification. It has two primary uses:

1. **Classification mode**: Score all annotated introns against expectations for U12 introns, and classify introns as either U2- or U12-type using a support-vector machine (SVM)-based approach.
2. **Extraction mode**: Retrieve all annotated intron sequences and associated metadata (using the `-s` flag).

intronIC supports multiple input modes:
- Genome + annotation (GFF3/GTF) for comprehensive analysis
- Genome + BED file for coordinate-based extraction
- Pre-extracted sequences (`.iic` format) for classification-only runs

### Classification basics

By default, introns with probability scores >90% are classified as U12-type (which means a relative score >0). This score threshold is likely to be conservative for most species, which hopefully means relatively few false-positives but possibly some number of false-negatives.

One useful sanity check can be to examine the `plot.scatter.iic.png` and `plot.hex.iic.png` figures by eye to see whether there is clear separation between putative intron types.

For example, here is the score scatter plot for introns in human (each point is an intron, and the x and y axes are the z-scores for the 5'SS and BPS motifs, respectively), with introns classified as U12-type at a probability >90% in green:

<p align="center">
  <img src="https://github.com/glarue/intronIC/blob/main/images/homo_sapiens.cds.example.plot.scatter.iic.png" width="500" />
</p>

Here are the same kinds of plots for species with significant (_D. melanogaster_) and complete (_C. elegans_) minor intron loss:

_D. melanogaster_             |  _C. elegans_
:-------------------------:|:-------------------------:
![](https://github.com/glarue/intronIC/blob/main/images/drosophila_melanogaster.cds.example.plot.scatter.iic.png)  |  ![](https://github.com/glarue/intronIC/blob/main/images/caenorhabditis_elegans.example.plot.scatter.iic.png)

The _C. elegans_ plot highlights the presence of a handful of spuriously U12-like introns (red)—previously described in the literature—whose separation from the main cluster of introns is much less clear than in the case of the true positives in _D. melanogaster_.

### Intron scoring applies to unique introns only

Importantly, by default `intronIC` _only processes introns with unique coordinates from the longest annotated isoform for each gene_ (though this behavior is adjustable). Therefore, the same intron from multiple isoforms will only be included once, and named based upon the longest isoform. See [Training data and PWMs](Training-data-and-PWMs) and [Data filtering notes](Data-filtering-notes) for additional caveats.

### Brief method summary

`intronIC` should be able to process most annotations (even kinda crappy ones) provided they roughly adhere to [GFF3/GTF](https://en.wikipedia.org/wiki/General_feature_format) formatting standards, and produce a set of output files described in detail on the [Output files](Output-files) page. In order to work with `intronIC`, the annotation file must have parent information in the last column, such that all features (`CDS` or `exon`) from the same transcript/gene can be associated with one another. Beyond that requirement, the parser should be fairly flexible.

At a high level, `inronIC` works by aggregating all of the CDS/exon sequences under their parent transcripts and/or genes based on the parent-child relationships given by the last column in the annotation file. `CDS` features are used preferentially, as they allow intron phase to be determined, but `exon` features are also used in cases where they define unique introns (unless run with `-f cds`).

Then, assuming the classification mode is being used, it will score the introns against configurable position-weight matrices, do the same with training data for U2- and U12-type introns, feed that information into an SVM optimization routine and output a set of files containing intron sequences, metadata and classification information.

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

intronIC includes several advanced capabilities:

- **YAML configuration files** for managing complex parameter sets
- **Pretrained models** with adaptive normalization for cross-species classification
- **Species-specific prior adjustment** for U12-absent or U12-poor lineages
- **Ensemble training** with cross-validation for robust model building
- **Parallel processing** for improved performance on large genomes
- **Streaming mode** (`--streaming`) for ~85% memory reduction on large genomes

See [Quick start](Quick-start) for further instructions on getting set up and checking your installation on test data.
