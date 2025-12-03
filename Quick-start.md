# Quick start/testing

## Installation

If you have (or can get) `pip`, running it on this repo is the easiest way to install the most recent version of `intronIC` (if you have multiple versions of Python installed, **be sure to use the appropriate Python 3 version** e.g. `python3` instead of `python` in the following commands):

```console
python -m pip install git+https://github.com/glarue/intronIC
```

Alternatively, you can get the last stable version published to PyPI:

```console
python -m pip install intronIC
```

If successful, `intronIC` should now be callable from the command-line.

To upgrade to the latest version from a previous one, include `--upgrade` in either of the previous `pip` commands, e.g. 

```console
python -m pip install git+https://github.com/glarue/intronIC --upgrade
```

Otherwise, you can simply clone this repository to your local machine using `git`:

```console
git clone https://github.com/glarue/intronIC.git
cd intronIC/intronIC
```

If you clone the repo, you may also wish to add `intronIC/intronIC` to your system PATH (how best to do this depends on your platform).

## Dependencies

* [Python >=3.3](https://www.python.org/downloads/)
* [numpy & scipy](https://www.scipy.org/scipylib/download.html)
* [scikit-learn >=0.20.1](http://scikit-learn.org/stable/index.html)
* [biogl](https://github.com/glarue/biogl)
* [matplotlib](https://matplotlib.org/) (optional, required for plotting)

To install dependencies separately using `pip`, do

`python3 -m pip install numpy scipy matplotlib scikit-learn biogl`

`intronIC` was built and tested on Linux, but should run on Windows or Mac OSes without too much trouble (I say that now...).

## Useful arguments

The required arguments for any classification run include a name (`-n`; see [note](#A-note-on-the--n-name-argument) below), along with:

1. Genome (`-g`) and annotation/BED (`-a`, `-b`) files or,
2. Intron sequences file (`-q`) (see [Training data and PWMS](Training-data-and-PWMs) for formatting information, which matches the reference sequence format)

By default, `intronIC` **includes non-canonical introns**, and considers **only the longest isoform of each gene**. Helpful arguments may include:

* `-p`  parallel processes, which can significantly reduce runtime

* `-f cds`  use only `CDS` features to identify introns (by default, uses both `CDS` and `exon` features)

* `--no-nc` exclude introns with non-canonical (non-`GT-AG`/`GC-AG`/`AT-AC`) boundaries

* `-i`  include introns from multiple isoforms of the same gene (default: longest isoform only)

* `--flank-len`  set exonic flank length (default: 100 bp)

* `--config`  path to YAML configuration file for advanced settings

## Configuration files

intronIC supports YAML configuration files for managing complex runs. Configuration files are searched in this order:

1. Path specified by `--config`
2. `.intronIC.yaml` in current directory
3. `~/.config/intronIC/config.yaml`
4. `~/.intronIC.yaml` in home directory
5. Built-in defaults

CLI arguments always override config file values. To generate a template configuration file:

```bash
intronIC --generate-config > my_config.yaml
```

Example configuration:

```yaml
scoring:
  threshold: 95.0
  exclude_noncanonical: false

extraction:
  flank_length: 100
  feature_type: both

performance:
  processes: 8
```

Use with:

```bash
intronIC --config my_config.yaml -g genome.fa -a annotation.gff -n species
```

## Running on test dataset

* If you have installed via `pip`, first download the chromosome 19 [FASTA](https://github.com/glarue/intronIC/raw/master/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.fa.gz) and [GFF3](https://github.com/glarue/intronIC/raw/master/intronIC/test_data/Homo_sapiens.Chr19.Ensembl_91.gff3.gz) sample files into a directory of your choice.

* If you have cloned the repo, first change to the `/intronIC/intronIC/test_data` subdirectory, which contains Ensembl annotations and sequence for chromosome 19 of the human genome. Replace `intronIC` with `../intronIC.py` in the following examples.

### Classify annotated introns

```
intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens
```

The various output files contain different information about each intron; information can be cross-referenced by using the intron label (usually the first column of the file). U12-type introns are those (by default) with probability scores >90%, or equivalently (depending on the output file) relative scores >0. For example, here is an example U12-type AT-AC intron from the `meta.iic` file:

```
HomSap-gene:ENSG00000141837@transcript:ENST00000614285-intron_1(47);[c:-1]      10.0    AT-AC   GCC|ATATCCTTTT...TTTTCCTTAATT...AATAC|TCC       CACCTCCAACACCCTTCTTTTCTTTGAACAAGAT[TTTTCCTTAATT]CCCCAATAC       50719   transcript:ENST00000614285      gene:ENSG00000141837    1       47      3.9
     2       u12     cds
```

To retrieve all U12-type introns from this file, one can filter based on the relative score (2nd column; U12-type introns have relative scores >0), e.g.

```bash
awk '($2!="." && $2>0)' homo_sapiens.meta.iic
```

### Extract all annotated intron sequences

If you just want to retrieve all annotated intron sequences (without classification), add the `-s` flag:

```
intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens -s
```

See the rest of the Wiki for more extensive details about [[output files|Output-files]], [[usage info|Usage-info]], etc.

## A note on the `-n` (name) argument

By default, `intronIC` expects names in binomial (genus, species) form separated by a non-alphanumeric character, e.g. 'homo_sapiens', 'homo.sapiens', etc. `intronIC` then formats that name internally into a tag that it uses to label all output intron IDs, ignoring anything past the second non-alphanumeric character.

Output *files*, on the other hand, are named using the full name supplied via `-n`. If you'd prefer to have it leave whatever argument you supply to `-n` unmodified, use the `--na` flag.

If you are running multiple versions of the same species and would like to keep the same species abbreviations in the output intron data, simply add a tag to the end of the name, e.g. "homo_sapiens.v2"; the tags within files will be consistent ("HomSap"), but the file names across runs will be distinct.

## Resource usage

### Memory

Memory usage scales with genome annotation density. Typical requirements:

- **Human genome** (GRCh38): ~12 GB peak memory (standard mode)
- **Human genome with `--streaming`**: ~2-3 GB peak memory (~85% reduction)
- **Non-model genomes**: 2-5 GB depending on annotation density
- **Small genomes** (<50k introns): <1 GB

Memory usage is primarily driven by the number of annotated introns rather than genome size. For large genomes, use `--streaming` mode to dramatically reduce memory requirements.

### Streaming mode

For memory-constrained systems or very large genomes, use streaming mode:

```bash
intronIC -g genome.fa -a annotation.gff -n species --streaming
```

Streaming mode writes intron sequences to temporary storage during extraction, keeping only the scoring motifs in memory. This reduces peak memory usage by ~85% (e.g., 11 GB → 2 GB for human genome) at the cost of slightly slower I/O.

### Runtime

Runtime scales approximately linearly with the number of annotated introns:

- **Human genome**: ~30 minutes (single process, ~250k introns)
- **Non-model genomes**: typically 5-20 minutes
- **Small test datasets**: <1 minute

Using parallel processes (`-p`) can significantly reduce runtime for the scoring phase, though extraction is primarily I/O-bound.
