# Training data and PWMs

Default data files can be found in the `data` directory. They consist of the following:

### `[u2, u12]_reference.introns.iic[.gz]`

Intron sequences (**including any flanking exon sequence required for scoring**) to establish a score threshold. These should contain representative introns of both types for whatever species is being analyzed to produce the best results (although the default set should work well in many cases).

The default reference sets include introns found to be conserved across one or more groupings of species. In the U2-type set, all introns are conserved between human, mouse and zebrafish, and also between human, macaque and marmoset. The U12-type set contains human U12-type introns conserved in the previous groups, as well as between human, mouse, chicken and hagfish.


In addition, conserved human U12-type introns found in the [U12DB](http://genome.crg.es/datasets/u12/) ([Alioto 2007](https://www.ncbi.nlm.nih.gov/pubmed/17082203)) and [SpliceRack](http://katahdin.mssm.edu/splice/splice_matrix.cgi?database=spliceNew) ([Sheth et al. 2006](https://www.ncbi.nlm.nih.gov/pubmed/16914448)), and those with evidence of retention due to U12 spliceosome knockdown ([Madan et al. 2015](https://www.ncbi.nlm.nih.gov/pubmed/25586593), [Niemelä et al. 2014](https://www.ncbi.nlm.nih.gov/pubmed/24848017)) are also included. The identifiers for each intron follow either the naming convention used by intronIC, or begin with the U12DB identifier, and each line ends with a tag indicating the source(s) of their supporting evidence. Multiple independent sources of evidence were required for introns to be included in the U12-type training set. See the files themselves for additional details.

#### Reference sequence formatting

The required tab-separated columns in the reference sequence files are:

1. Name (or whitespace)
2. Upstream flanking sequence (>= the number of upstream bases in the 5' scoring region)
3. Intron sequence
4. Downstream flanking sequence (>= the number of downstream bases in the 3' scoring region)

*Some additional bookkeeping information is included in the default reference sequences*; if supplying your own sequences, only the above columns are necessary.

```
HomSap-ENSG00000174444@ENST00000307961-intron_3(9)      99.715  GGATGTTCTGATGCTGTTTGCTACCATGCATAATAGTCATGGGTTGGTATGTATGATGAAGCAGCTACAACTTTTATCTCTT
CTCAATTTTAGGTCATCAGACTAGTGCTGAGTCTTGGGGTACTGGCAGAGCTGTGGCTCGAATTCCCAGAGTTCGAGGTGGTGGGACTCACCGCTCTGGCCAGGGTGCTTTTGGAAAC        GTATCCTTTGTTTCACTACC
TAAGACTGGTCATCTCTGATGGAATTTAGCGGCCTGGGTCTGGTTTATTGATGATAATACGGTGTAAAAATATTACTTTTTTTTGTCTTGAAGAGAAGGGGCTTCATTTATATGGGGTTATTTTGCTTGCAATGATGTCGTAATTT
GCGTCTTACTCTGTTCTCAGCGACAGTTGCCTGCTGTCAGTAAGCTGGTACAGAAGGTTGACGAAAATTCTTACTGAGCAAGAAATAACCTTGTTGTAATTACTAAAATTTGAGAAATGTGATTCTTGACTGGAAAAATAG     
ATGTGTCGTGGAGGCCGAATGTTTGCACCAACCAAAACCTGGCGCCGTTGGCATCGTAGAGTGAACACAACCCAAAAACGATACGCCATCTGTTCTGCCCTGGCTGCCTCAGCCCTACCAGCACTGGTCATGTCTAAAGGTTTGTA
ATACTTTATATAAGAGAGTTTGATAGAAGAAATAAGACACCTACTATTTGATCA        10.1093/nar/gku391,10.1261/rna.071423.119,HomSap-CalJac-MicMur,HomSap-MusMus-DanRer,
U12DB,human-mouse-chicken-hagfish   6
```

### `scoring_matrices.fasta.iic`

> **Note:** This file has been superseded by `intronIC_scoring_PWMs.json` and moved to `data/archive/`. The JSON format is now the default.

### `intronIC_scoring_PWMs.json` (Current Default)

A unified JSON file containing all position-weight matrices (PWMs) for scoring intron splice site and branch point regions. This format consolidates all matrices including:

- U12-type AT-AC and GT-AG five prime, three prime, and branch point matrices
- U2-type GT-AG and GC-AG five prime and three prime matrices  
- U2-type branch point matrix (derived from Mercer et al. 2015)

Example structure:
```json
{
  "format_version": "1.0",
  "matrix_groups": [
    {
      "description": ["U12-type intron scoring matrices"],
      "matrices": {
        "u12_atac_five": {
          "start_index": -20,
          "sample_size": 114,
          "bases": ["A", "C", "G", "T"],
          "matrix": [
            [0.262295, 0.245901, 0.327868, 0.163934],
            ...
          ]
        }
      }
    }
  ]
}
```

The matrix names encode the intron type ("u12", "u2"), splice type ("atac", "gtag", "gcag"), and region ("five", "bp", "three"). Branch point matrices may include adenosine position variants (e.g., "u12-atac-bp-vA10").

#### Legacy Format (Archived)

The original `scoring_matrices.fasta.iic` format used FASTA-like headers:

```
>u12_atac_five  start=-20       (n=61)
A       C       G       T
0.262295082     0.2459016393    0.3278688525    0.1639344262
0.2295081967    0.262295082     0.1967213115    0.3114754098
0.2459016393    0.262295082     0.262295082     0.2295081967
```

This format is still supported for backwards compatibility but is no longer the default.

### `u2.conserved_empirical_bp_pwm.iic` (Archived)

A matrix derived from human U2-type introns conserved across mouse, zebrafish, and horseshoe crab, with branch point sequences extracted from [Mercer et al. 2015](https://pubmed.ncbi.nlm.nih.gov/25561518/). This matrix is now included in the main `intronIC_scoring_PWMs.json` file as `u2-gtag-bp`.

### Note: Any/all of the above files can be replaced as the defaults either permanently by modifying the existing files, or in one-off fashion using the `--pwms` and `--r`[`2`, `12`] command line arguments. The `--pwms` option supports `.json`, `.yaml`, and legacy `.iic` formats.