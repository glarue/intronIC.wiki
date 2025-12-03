# Example usage

* If you have installed via `pip`, first download the chromosome 19 [FASTA](https://github.com/glarue/intronIC/raw/master/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.fa.gz) and [GFF3](https://github.com/glarue/intronIC/raw/master/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.gff3.gz) sample files into a directory of your choice.

* If you have cloned the repo, first change to the `/intronIC/intronIC/test_data` subdirectory, which contains Ensembl annotations and sequence for chromosome 19 of the human genome. Replace `intronIC` with `../intronIC.py` in the following examples.

## Basic usage

To collect and classify all (non-redundant) annotated introns using the default pretrained model:

```bash
intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens
```

Alternatively, use an explicit model file:

```bash
intronIC -g genome.fa -a annotation.gff -n species --model species.model.pkl
```

## Training a new model

To train a model on-the-fly (slower, but optimized for your species):

```bash
intronIC -g genome.fa -a annotation.gff -n species --train
```

To train only (no genome needed, uses reference data):

```bash
intronIC train -n homo_sapiens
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
[#] [12] ([3] unique, [9] redundant) putatively misannotated U12 introns corrected in [homo_sapiens.annotation.iic]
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
[#] [10] putative AT-AC U12 introns found.
[#] [31] putative U12 introns found with scores > [90]%
[#] Adding scores to intron sequences file
[#] Generating figures
[#] Run finished in [7.161 minutes]
```

## Sequence extraction only

If only the intron sequences are desired, scoring can be bypassed using the `-s` flag which will significantly reduce the processing time and produce only a subset of the output files:

```bash
intronIC -g genome.fa -a annotation.gff -n species -s
```

## Using configuration files

For complex runs, use a YAML configuration file:

```bash
# Generate template
intronIC --generate-config > my_config.yaml

# Edit my_config.yaml to set desired options, then run:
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

## Advanced normalization options

For U12-absent species (e.g., C. elegans), use human normalization mode:

```bash
intronIC -g genome.fa -a annotation.gff -n species --normalizer-mode human --species-prior 1e-6
```

For reproducible normalization across runs, save and reuse normalizers:

```bash
# First run: fit and save normalizer
intronIC -g genome.fa -a annotation.gff -n species --normalizer-mode adaptive --save-normalizer

# Subsequent runs: load saved normalizer
intronIC -g subset.fa -a subset.gff -n species --load-normalizer species.normalizer.pkl
```

## Parallel processing

Speed up analysis with parallel processes:

```bash
intronIC -g genome.fa -a annotation.gff -n species -p 8
```

## Streaming mode (memory-efficient)

For large genomes or memory-constrained systems, use streaming mode to reduce memory usage by ~85%:

```bash
intronIC -g genome.fa -a annotation.gff -n species --streaming
```

This is especially useful for whole-genome analysis of vertebrates:

```bash
# Human genome: ~2 GB instead of ~12 GB peak memory
intronIC -g GRCh38.fa.gz -a gencode.gff3.gz -n homo_sapiens --streaming -p 8
```

Many additional options exist for a variety of use cases. Run `intronIC --help` for additional details and/or see the [[Usage info page|Usage-info]].