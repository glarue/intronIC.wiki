# Usage info

This page contains the complete CLI reference for intronIC. For practical examples, see [Example usage](Example-usage).

To get full usage information for `intronIC`, run `intronIC --help`:

```
usage: intronIC [-h] [--version] [--quiet] [--debug] [--config CONFIG_PATH]
                [--generate-config] [-n SPECIES_NAME] [-o OUTPUT_DIR]
                [-g GENOME] [-a ANNOTATION] [-b BED] [-q SEQUENCE_FILE]
                [--model MODEL | --train]
                [--normalizer-mode {human,adaptive,auto}]
                [--species-prior PRIOR] [--load-normalizer PATH]
                [--save-normalizer] [--pretrained-model PRETRAINED_MODEL]
                [-f {cds,exon,both}] [--min-intron-len MIN_INTRON_LEN] [-i]
                [-v] [-d] [--flank-len FLANK_LEN] [--no-nc-ss-adjustment] [-s]
                [-t THRESHOLD] [--no-nc] [--pseudocount PSEUDOCOUNT]
                [--no-ignore-nc-dnts] [--five-score-coords START END]
                [--bp-region-coords START END]
                [--three-score-coords START END]
                [--reference-u12s REFERENCE_U12S]
                [--reference-u2s REFERENCE_U2S] [--pwms PWMS] [-C C]
                [--n-models N_MODELS] [--max-iter MAX_ITER]
                [--eval-mode {nested_cv,split,none}] [--n-cv-folds N_CV_FOLDS]
                [--test-fraction TEST_FRACTION]
                [--n-optimization-rounds N_OPTIMIZATION_ROUNDS]
                [--use-fold-averaged-params] [-p PROCESSES]
                [--cv-processes CV_PROCESSES] [--clean-names]
                [--no-clean-names] [-u] [--no-abbreviate]
                [--abbreviate-filenames] [--seed SEED]
                {train,classify} ...

intronIC: Intron classification and extraction tool

positional arguments:
  {train,classify}      Command to run (default: classify if not specified)
    train               Train a classifier on reference data only (no
                        genome/annotation needed)
    classify            Extract and classify introns from genome/annotation

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
  --quiet               Suppress non-essential output
  --debug               Enable debug logging
  --config CONFIG_PATH  Path to configuration file (auto-loads from standard
                        paths if not specified)
  --generate-config     Generate configuration file template and exit
  -n SPECIES_NAME, --species-name SPECIES_NAME, --species_name SPECIES_NAME
                        Species name for output files (e.g., homo_sapiens)
  -o OUTPUT_DIR, --output-dir OUTPUT_DIR, --output_dir OUTPUT_DIR
                        Output directory (default: current directory)
  --normalizer-mode {human,adaptive,auto}, --normalizer_mode {human,adaptive,auto}
                        Normalizer mode for pretrained model classification
                        (default: auto): human: Use scaler from training
                        species (recommended for U12-absent genomes) adaptive:
                        Refit scaler on experimental data (experimental, may
                        cause FPs in U12-free species) auto: Use human if
                        available in model, otherwise adaptive
  --species-prior PRIOR
                        Expected U12 prior for target species (0 to 1).
                        Adjusts classification probabilities via Bayes rule to
                        account for different U12 base rates. Recommended
                        values: - 0.005: Human-like species (default if not
                        specified) - 1e-6: U12-absent species (C. elegans,
                        many fungi) - 1e-4: U12-poor species Lower values
                        reduce false positives in U12-free lineages.
  --load-normalizer PATH
                        Load a saved normalizer from a previous run (for
                        reproducible normalization). When using adaptive mode
                        on a species, the first run on the full genome should
                        fit and save a normalizer. Subsequent runs on subsets
                        can reuse this normalizer for consistency. Only
                        applies when using --normalizer-mode adaptive. The
                        normalizer is automatically saved as
                        <output_prefix>.normalizer.pkl
  --save-normalizer     Save the fitted normalizer for future runs (adaptive
                        mode only). Use this on your first full-genome run for
                        a species to establish a reference normalization.
                        Future runs can use --load-normalizer to reuse this
                        normalization. Saved to <output_prefix>.normalizer.pkl

input selection:
  Choose one mode: (1) -g + -a for annotation, (2) -g + -b for BED, or (3) -q for sequences

  -g GENOME, --genome GENOME
                        Path to genome FASTA file (required with -a or -b)
  -a ANNOTATION, --annotation ANNOTATION
                        Path to GFF3/GTF annotation file (requires -g)
  -b BED, --bed BED     Path to BED file with intron coordinates (requires -g)
  -q SEQUENCE_FILE, --sequence-file SEQUENCE_FILE, --sequence_file SEQUENCE_FILE
                        Path to pre-extracted intron sequences (.iic format)

model source (choose one):
  --model MODEL         Path to pretrained model (.model.pkl)
  --train               Train model on-the-fly (slower, includes full training
                        and evaluation)
  --pretrained-model PRETRAINED_MODEL, --pretrained_model PRETRAINED_MODEL
                        (Deprecated: use --model) Path to pretrained model

extraction parameters:
  -f {cds,exon,both}, --feature {cds,exon,both}
                        Feature type to extract from (default: both)
  --min-intron-len MIN_INTRON_LEN, --min_intron_len MIN_INTRON_LEN
                        Minimum intron length (default: 30)
  -i, --allow-multiple-isoforms, --allow_multiple_isoforms
                        Include non-longest isoforms
  -v, --no-intron-overlap, --no_intron_overlap
                        Exclude overlapping introns
  -d, --include-duplicates, --include_duplicates
                        Include duplicate coordinate introns
  --flank-len FLANK_LEN, --flank_len FLANK_LEN
                        Exonic flank length (default: 100)
  --no-nc-ss-adjustment, --no_nc_ss_adjustment
                        Disable U12 boundary correction

scoring parameters:
  -s, --sequences-only, --sequences_only
                        Extract sequences only, skip classification
  -t THRESHOLD, --threshold THRESHOLD
                        U12 probability threshold 0-100 (default: 90)
  --no-nc, --no_nc      Exclude non-canonical introns from scoring
  --pseudocount PSEUDOCOUNT
                        PWM pseudocount (default: 0.0001)
  --no-ignore-nc-dnts, --no_ignore_nc_dnts
                        Include terminal dinucleotides in non-canonical
                        scoring
  --five-score-coords START END, --five_score_coords START END
                        5' splice site region (default: -3 9)
  --bp-region-coords START END, --bp_region_coords START END
                        Branch point region (default: -55 -5)
  --three-score-coords START END, --three_score_coords START END
                        3' splice site region (default: -6 4)

training parameters (only with --train):
  --reference-u12s REFERENCE_U12S, --reference_u12s REFERENCE_U12S
                        Custom U12 reference sequences
  --reference-u2s REFERENCE_U2S, --reference_u2s REFERENCE_U2S
                        Custom U2 reference sequences
  --pwms PWMS           Custom PWM matrix file
  -C C                  Fixed SVM C parameter (skips optimization)
  --n-models N_MODELS, --n_models N_MODELS
                        Number of ensemble models (default: 1)
  --max-iter MAX_ITER, --max_iter MAX_ITER
                        Maximum SVM iterations (default: 50000)
  --eval-mode {nested_cv,split,none}, --eval_mode {nested_cv,split,none}
                        Evaluation mode (default: nested_cv)
  --n-cv-folds N_CV_FOLDS, --n_cv_folds N_CV_FOLDS
                        Cross-validation folds (default: 5)
  --test-fraction TEST_FRACTION, --test_fraction TEST_FRACTION
                        Test fraction for split mode (default: 0.2)
  --n-optimization-rounds N_OPTIMIZATION_ROUNDS, --n_optimization_rounds N_OPTIMIZATION_ROUNDS
                        Optimization rounds (default: 5)
  --use-fold-averaged-params
                        Use fold-averaged hyperparameters from nested CV
                        instead of re-optimizing on full dataset (better
                        cross-species generalization)

performance options:
  -p PROCESSES, --processes PROCESSES
                        Parallel processes for scoring (default: 1)
  --cv-processes CV_PROCESSES, --cv_processes CV_PROCESSES
                        Processes for cross-validation (default: same as -p)
  --streaming           Streaming mode: write sequences to temp storage during
                        extraction, keep only scoring motifs in memory. ~85%
                        memory savings for large genomes (e.g., 11 GB → 2 GB
                        for human). Slightly slower due to I/O.

output options:
  --clean-names, --clean_names
                        Remove "transcript:" and "gene:" prefixes (default:
                        True)
  --no-clean-names, --no_clean_names
                        Keep ID prefixes
  -u, --uninformative-naming, --uninformative_naming
                        Use simple naming scheme
  --no-abbreviate, --no_abbreviate, --na
                        Use full species name in outputs
  --abbreviate-filenames, --abbreviate_filenames, --afn
                        Abbreviate species name in filenames
  --no-headers, --no_headers
                        Omit column headers from output files (default:
                        include headers)

advanced options:
  --seed SEED           Random seed (default: 42)

Examples:
  # Train a model on reference data (no genome needed!)
  intronIC train -n homo_sapiens

  # Classify introns with pretrained model
  intronIC classify -g genome.fa -a annotation.gff -n species --model species.model.pkl

  # Classify and train on-the-fly
  intronIC classify -g genome.fa -a annotation.gff -n species --train

  # Backward compatible (no subcommand = classify)
  intronIC -g genome.fa -a annotation.gff -n species --model species.model.pkl
```
