# Example usage

This page provides practical examples for common intronIC use cases. For full argument documentation, see the [Usage info](Usage-info) page.

## Quick test

The easiest way to verify your installation:

```bash
# Run bundled test (Human Chr19, ~1 min with -p 4)
intronIC test -p 4

# Show test data location on your system
intronIC test --show-only
```

## Test data for manual runs

If you prefer to run classification manually with test data:

* Test data is bundled with the package—use `intronIC test --show-only` to find its location
* Alternatively, download the chromosome 19 test files:
  - [FASTA](https://github.com/glarue/intronIC/raw/main/src/intronIC/data/test_data/Homo_sapiens.Chr19.Ensembl_91.fa.gz)
  - [GFF3](https://github.com/glarue/intronIC/raw/main/src/intronIC/data/test_data/Homo_sapiens.Chr19.Ensembl_91.gff3.gz)

## Basic usage

### Classification (recommended for most users)

The default pretrained model is loaded automatically:

```bash
intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz \
         -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz \
         -n homo_sapiens
```

This works for virtually all species. You can optionally specify a custom model:

```bash
intronIC -g genome.fa -a annotation.gff -n species --model custom.model.pkl
```

### Training a new model

To train a model on reference sequences:

```bash
intronIC train -n homo_sapiens
```

This creates a `.model.pkl` file that can be used for classification; model training (depending on selected options) can take many hours. The default model should serve most users well in most cases.

### Extracting intron sequences only

To extract introns without classification:

```bash
intronIC extract -g genome.fa -a annotation.gff -n species
```

Information about the run will be printed to the screen; this same information (plus some additional details) can be found in the `.iic.log` file. The excerpt below is illustrative — exact line counts, status lines, and model-loading messages may differ across versions.

```
================================================================================
intronIC v3.0.0
Started: 2025-12-08 12:44:39
================================================================================

Command and Configuration:
  Command: /home/glarue/code/intronIC/.pixi/envs/default/bin/intronIC -g GCF_000001405.40_GRCh38.p14_genomic.fna.gz -a
GCF_000001405.40_GRCh38.p14_genomic.gff.gz -n homo_sapiens.cds -p 8 -f cds
  Working directory: /home/glarue/code/intronIC/run_tests/hsapiens
  Run name: homo_sapiens.cds
  Input mode: annotation
  Classification threshold: 90.0%
  Output directory: /home/glarue/code/intronIC/run_tests/hsapiens
  Genome: /home/glarue/code/intronIC/run_tests/hsapiens/GCF_000001405.40_GRCh38.p14_genomic.fna.gz
  Annotation: /home/glarue/code/intronIC/run_tests/hsapiens/GCF_000001405.40_GRCh38.p14_genomic.gff.gz
  Model: /home/glarue/code/intronIC/src/intronIC/data/default_pretrained.model.pkl

ℹ Streaming mode: processing per-contig
ℹ Loading pretrained model from /home/glarue/code/intronIC/src/intronIC/data/default_pretrained.model.pkl
Loaded pmotif_adjudicated bundle (raw-feature RBF SVM ensemble, 42 sub-models)
ℹ Loading PWM matrices
ℹ Indexing annotation: GCF_000001405.40_GRCh38.p14_genomic.gff.gz
Indexed 4,932,571 annotations across 705 contigs
ℹ Using indexed genome access: GCF_000001405.40_GRCh38.p14_genomic.fna.gz
ℹ Processing 705 contigs in parallel (8 processes)
Merging output: 202,594 (11.89%) scored + 45,650 (2.68%) omitted = 248,244 (14.56%) total introns for output files
ℹ Streaming classification complete: 202,594 introns classified
Total genes: 55,619, introns generated: 1,704,427

Intron Filtering Summary:
┌────────────────────────────┬────────────┬────────────┐
│ Category                   │ Included   │ Excluded   │
├────────────────────────────┼────────────┼────────────┤
│   Duplicates               │          0 │  1,457,363 │
│   Too short                │          0 │        240 │
│   Ambiguous bases          │          0 │          4 │
│   Non-canonical            │        525 │          0 │
│   Overlapping              │          0 │          0 │
│   Alternative isoform      │          0 │     45,211 │
├────────────────────────────┼────────────┼────────────┤
│ Total excluded             │            │  1,502,818 │
│ Retained for scoring       │            │    201,414 │
└────────────────────────────┴────────────┴────────────┘


Classification Results (threshold: 90.0%):
┌──────────────────────┬───────────┬────────────┐
│ Type                 │ Count     │ Percentage │
├──────────────────────┼───────────┼────────────┤
│ U12-type (total)     │       702 │      0.35% │
│ U12-type (AT-AC)     │       185 │      0.09% │
│ U2-type              │   201,892 │     99.65% │
├──────────────────────┼───────────┼────────────┤
│ Total                │   202,594 │    100.00% │
└──────────────────────┴───────────┴────────────┘
```

## Sequence extraction only

If only the intron sequences are desired, use the `extract` subcommand which skips classification and produces only a subset of the output files:

```bash
intronIC extract -g genome.fa -a annotation.gff -n species
```

## Using configuration files

For complex or reproducible runs, use a YAML configuration file:

```bash
# Generate a template configuration file
intronIC --generate-config > my_config.yaml

# Edit my_config.yaml, then run:
intronIC --config my_config.yaml -g genome.fa -a annotation.gff -n species
```

Example configuration:

```yaml
scoring:
  threshold: 90.0
  exclude_noncanonical: false

extraction:
  flank_length: 100
  feature_type: both

training:
  ensemble:
    n_models: 42
  eval_mode: nested_cv

performance:
  processes: 8
```

## Note on legacy normalization / discount flags

intronIC v3 scores the **background-corrected raw motif log-odds** directly — there is no per-species z-normalization, and all per-species adaptation now lives in the output-level [species adjudicator](Technical-algorithm#species-adjudicator). The old normalization and continuous-discount workflows have been removed. The corresponding flags — `--normalizer-mode`, `--load-normalizer`, `--save-normalizer`, `--no-continuous-discount`, and the `--discount-*` family — are now **accepted-but-ignored no-ops**, retained only so older command lines still run. No normalizer setup is required for any genome size; single-intron and tiny-annotation runs work out of the box.

## Parallel processing

Speed up analysis with parallel processes (streaming mode is default and scales efficiently):

```bash
intronIC -g genome.fa -a annotation.gff -n species -p 8
```

The `-p` flag parallelizes the entire extraction and scoring pipeline. With streaming mode (default), using `-p 5-10` typically provides 2-3× speedup with moderate memory usage.

## Memory modes

`--streaming` and `--in-memory` produce **bit-identical** classifications (covered by `tests/integration/test_streaming_equivalence.py`); the choice is purely a runtime/memory tradeoff. Approximate reference run on full human GRCh38.p13 + NCBI RefSeq GFF, ~257k scored introns, `-p 5` (peak RSS is data-bound; wall time is a v2.7-era figure — v3's single-ensemble scoring is typically faster):

| Mode | Wall time | Peak RSS |
| --- | --- | --- |
| `--streaming` (default) | ≲40 min | ~5.3 GB |
| `--in-memory` | (similar wall time, roughly 2× peak memory) | |

### Streaming mode (default)

```bash
# Streaming mode is automatic — no flag needed
intronIC -g GRCh38.fa.gz -a gencode.gff3.gz -n homo_sapiens -p 8
```

Streaming writes intron sequences to a temporary on-disk SQLite database during extraction, keeps only scoring motifs in memory, and parallelizes each phase (extraction, BG correction, PWM scoring, classification) per-contig.

### In-memory mode

```bash
intronIC -g genome.fa -a annotation.gff -n species --in-memory
```

In-memory loads all intron sequences into memory at extraction time. It is also the path used internally by the `-q`/`--sequence-file` and `-b`/`--bed` input modes (those bypass the per-contig streaming pipeline). On small single-contig inputs the per-contig overhead of streaming mode means in-memory is somewhat faster; on multi-contig genomes the two are roughly tied at typical parallelism levels.

---

Many additional options exist for a variety of use cases. Run `intronIC --help` for additional details and/or see the [Full usage info](Usage-info) page.