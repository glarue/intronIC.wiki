# Training data and PWMs

Default data files can be found in the `data` directory. They consist of the following:

## Reference intron sequences

### `[u2, u12]_reference.introns.iic[.gz]`

Intron sequences (**including any flanking exon sequence required for scoring**) used to establish classification boundaries. These should contain representative introns of both types for whatever species is being analyzed to produce the best results (although the default set should work well in many cases).

#### Default reference sets

The default reference sets include introns found to be conserved across one or more groupings of species:

**U2 reference set:**
- Introns conserved between human, mouse, and zebrafish
- Additionally conserved between human, macaque, and marmoset
- Provides a robust U2-type baseline across vertebrates

**U12 reference set:**
- Human U12-type introns conserved in the above groups
- Introns conserved between human, mouse, chicken, and hagfish
- Conserved introns from [U12DB](http://genome.crg.es/datasets/u12/) ([Alioto 2007](https://doi.org/10.1093/nar/gkl842))
- Conserved introns from [SpliceRack](http://katahdin.mssm.edu/splice/splice_matrix.cgi?database=spliceNew) ([Sheth et al. 2006](https://doi.org/10.1093/nar/gkj456))
- Introns with evidence of retention due to U12-dependent spliceosome knockdown ([Madan et al. 2015](https://doi.org/10.1101/gad.259895.115); [Niemelä et al. 2014](https://doi.org/10.1093/nar/gku293))

**Inclusion criteria:** Multiple independent sources of evidence were required for introns to be included in the U12-type training set. The identifiers for each intron follow either the naming convention used by intronIC or begin with the U12DB identifier. Each line ends with a tag indicating the source(s) of supporting evidence.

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

---

## Position-weight matrices

### `intronIC_scoring_PWMs.json` (Default)

A unified JSON file containing all position-weight matrices (PWMs) for scoring intron splice site and branch point regions. This is the recommended format for v2.

**Included matrices:**
- U12-type AT-AC and GT-AG: 5' splice site, 3' splice site, and branch point
- U2-type GT-AG and GC-AG: 5' splice site and 3' splice site
- U2-type branch point (derived from [Mercer et al. 2015](https://doi.org/10.1101/gr.182477.114))

**JSON structure:**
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

**Matrix naming convention:** `{type}_{boundary}_{region}[_v{version}]`
- `type`: `u12` or `u2`
- `boundary`: `atac`, `gtag`, `gcag`
- `region`: `five`, `bp`, `three`
- `version` (optional): For branch point variants (e.g., `vA10`)

### `scoring_matrices.fasta.iic` (Legacy)

The original FASTA-like format is still supported for backwards compatibility but is no longer the default.

```
>u12_atac_five  start=-20       (n=61)
A       C       G       T
0.262295082     0.2459016393    0.3278688525    0.1639344262
0.2295081967    0.262295082     0.1967213115    0.3114754098
0.2459016393    0.262295082     0.262295082     0.2295081967
```

---

## Customization

Any/all of the above files can be replaced as the defaults either permanently by modifying the existing files, or in one-off fashion using the `--pwms` and `--reference-u12s`/`--reference-u2s` command line arguments. The `--pwms` option supports `.json`, `.yaml`, and legacy `.iic` formats.