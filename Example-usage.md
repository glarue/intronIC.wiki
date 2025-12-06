# Example usage

This page provides practical examples for common intronIC use cases. For full argument documentation, see the [Usage info](Usage-info) page.

## Test data setup

* If you installed via `pip`, download the chromosome 19 test files:
  - [FASTA](https://github.com/glarue/intronIC/raw/master/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.fa.gz)
  - [GFF3](https://github.com/glarue/intronIC/raw/master/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.gff3.gz)

* If you cloned the repo, the test data is in `intronIC/test_data/`.

## Basic usage

### Classification with pretrained model (fastest)

Use the default pretrained model for immediate classification:

```bash
intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz \
         -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz \
         -n homo_sapiens
```

Or explicitly specify a model:

```bash
intronIC -g genome.fa -a annotation.gff -n species --model species.model.pkl
```

### Training a new model

To train a model on reference sequences:

```bash
intronIC train -n homo_sapiens
```

This creates a `.model.pkl` file that can be used for classification.

### Extracting intron sequences only

To extract introns without classification:

```bash
intronIC extract -g genome.fa -a annotation.gff -n species
```

Information about the run will be printed to the screen; this same information (plus some additional details) can be found in the `log.iic` file:

```
[#] Starting run on [homo_sapiens (HomSap)]
[#] Run command: [/home/glarue/Documents/Coding/Python/Research/intronIC/intronIC -g /home/glarue/Documents/Coding/Python/Research/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.fa.gz -a /home/glarue/Documents/Coding/Python/Research/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens]
[#] Using [cds,exon] features to define introns
[#] [58933] introns found in [Homo_sapiens.Chr19.Ensembl_91.gff3.gz]
[#] [38681] introns with duplicate coordinates excluded
[#] [8178] introns omitted from scoring based on the following criteria:
[#] * short (<30 nt): 66
[#] * ambiguous nucleotides in scoring regions: 0
[#] * non-canonical boundaries: 0
[#] * overlapping coordinates: 0
[#] * not in longest isoform: 8112
[#] Most common non-canonical splice sites:
[#] * AT-AG (17/328, 5.18%)
[#] * GT-TG (12/328, 3.66%)
[#] * GG-AG (12/328, 3.66%)
[#] * GA-AG (11/328, 3.35%)
[#] * AG-AG (10/328, 3.05%)
[#] [12] ([3] unique, [9] redundant) putatively misannotated U12-type introns corrected in [homo_sapiens.annotation.iic]
[#] [12074] introns included in scoring analysis
[#] [11272] introns used to build U2 branch point matrix (5'SS in bottom [95]th percentile)
[#] Scoring introns using the following regions: [five, bp]
[#] Raw scores calculated for [20689] U2 and [387] U12 reference introns
[#] Raw scores calculated for [12074] experimental introns
[#] Non-redundant training sets: [20556] U2, [387] U12
[#] Training SVM using reference data
Starting optimization round 1/5
Starting optimization round 2/5
Starting optimization round 3/5
Starting optimization round 4/5
Starting optimization round 5/5
[#] Range for 'C' after [5] rounds of optimization: [976.5411685881514]-[976.5419176464368]
[#] Set classifier value for 'C': [976.5415431172212]
[#] Training classifier with optimized hyperparameters
[#] Average classifier performance on training data:
	F1	[1.0]
	P-R AUC	[1.0]
[#] Classifier performance details:
              precision    recall  f1-score   support

          U2       1.00      1.00      1.00      4112
         U12       1.00      1.00      1.00        77

    accuracy                           1.00      4189
   macro avg       1.00      1.00      1.00      4189
weighted avg       1.00      1.00      1.00      4189

[#] [1] putative U12 scores were not robust to boundary switching
[#] [10] putative AT-AC U12-type introns found.
[#] [31] putative U12-type introns found with scores > [90]%
[#] Adding scores to intron sequences file
[#] Generating figures
[#] Run finished in [7.161 minutes]
```

## Sequence extraction only

If only the intron sequences are desired, use the `extract` subcommand which skips classification and produces only a subset of the output files:

```bash
intronIC extract -g genome.fa -a annotation.gff -n species
```

Alternatively, you can use `intronIC classify -s` to achieve the same result.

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
  threshold: 95.0
  exclude_noncanonical: false

extraction:
  flank_length: 100
  feature_type: both

training:
  n_models: 15
  eval_mode: nested_cv

performance:
  processes: 8
```

## Cross-species classification

### For U12-containing species

Standard classification uses adaptive normalization by default:

```bash
intronIC -g genome.fa -a annotation.gff -n drosophila_melanogaster
```

### For U12-absent species (e.g., C. elegans)

Use human normalization mode and a reduced species prior to minimize false positives:

```bash
intronIC -g genome.fa -a annotation.gff -n caenorhabditis_elegans \
         --normalizer-mode human --species-prior 1e-6
```

### Reproducible normalization across runs

For consistent results when analyzing subsets of a genome:

```bash
# First run: fit and save normalizer on full genome
intronIC -g genome.fa -a annotation.gff -n species \
         --normalizer-mode adaptive --save-normalizer

# Subsequent runs: reuse the normalizer
intronIC -g subset.fa -a subset.gff -n species \
         --load-normalizer species.normalizer.pkl
```

## Parallel processing

Speed up analysis with parallel processes (streaming mode is default and scales efficiently):

```bash
intronIC -g genome.fa -a annotation.gff -n species -p 8
```

The `-p` flag parallelizes the entire extraction and scoring pipeline. With streaming mode (default), using `-p 5-10` typically provides 2-3× speedup with moderate memory usage.

## Memory modes

### Streaming mode (default)

Streaming mode is now the default and provides the best balance of speed and memory efficiency:

```bash
# Streaming mode is automatic - no flag needed
intronIC -g genome.fa -a annotation.gff -n species

# Human genome example: ~2-6 GB peak memory (depending on -p)
intronIC -g GRCh38.fa.gz -a gencode.gff3.gz -n homo_sapiens -p 8
```

**Benefits:**
- 85% memory savings vs. in-memory mode
- 2-3× faster with parallel processing
- Smooth progress bars with real-time updates

### In-memory mode (legacy)

For very small genomes or debugging, you can opt into in-memory mode:

```bash
intronIC -g genome.fa -a annotation.gff -n species --in-memory
```

This loads the full genome into memory. Only recommended for genomes <100 MB.

---

Many additional options exist for a variety of use cases. Run `intronIC --help` for additional details and/or see the [Full usage info](Usage-info) page.