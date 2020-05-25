# Quick start/testing

## Dependencies

* [Python >=3.3](https://www.python.org/downloads/)
* [numpy & scipy](https://www.scipy.org/scipylib/download.html)
* [scikit-learn >=0.20.1](http://scikit-learn.org/stable/index.html)
* [biogl](https://github.com/glarue/biogl)
* [matplotlib](https://matplotlib.org/) (optional, required for plotting)

To install dependencies using `pip`, do

`python -m pip install numpy scipy matplotlib scikit-learn biogl`

`intronIC` was built and tested on Linux, but should run on Windows or Mac OSes without much trouble (I say that now...).

To test the installation, change to the `test_data` subdirectory, which contains Ensembl annotations for chr 19 of the human genome.

## Classify annotated introns

* `../intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens`

## Extract all annotated intron sequences

If you just want to retrieve all annotated intron sequences, add the `-s` flag:

* `../intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens -s`

See the rest of the Wiki for more extensive details about output files, run modes, etc.
