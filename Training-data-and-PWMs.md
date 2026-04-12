# Training data and PWMs

Default data files can be found in the `data` directory. They consist of the following:

## Reference intron sequences

### `[u2, u12]_reference.introns.iic[.gz]`

Intron sequences (**including any flanking exon sequence required for scoring**) used to establish classification boundaries. These should contain representative introns of both types for whatever species is being analyzed to produce the best results (although the default set should work well in many cases).

#### Default reference sets (v2.2.0)

**U12 reference set (472 introns):**
- IPA-conserved gold standard: human U12-type introns with conservation evidence across multiple species via intron position analysis (IPA)
- Branch point positions derived from CoLa-seq empirical data ([Zeng et al. 2022](https://doi.org/10.1016/j.molcel.2022.11.004))
- Supersedes the previous 387-intron set which drew from U12DB, SpliceRack, and retention studies

**U2 reference set (30,155 introns):**
- 20,690 original: human U2 introns conserved across vertebrate species groups (human-mouse-zebrafish, human-macaque-marmoset)
- 9,465 IPA-conserved: additional U2 introns with cross-species conservation evidence, providing broader diversity in the U2 tail distribution
- 535 sequence-identical duplicates removed after merging (flanking sequences truncated to 50 bp for consistency)

**Inclusion criteria:** U12 introns require IPA conservation support. U2 introns are drawn from both the original conserved set and the IPA analysis to ensure adequate coverage of rare U2 sequence patterns that overlap with U12 feature space.

#### Reference sequence formatting

The required tab-separated columns in the reference sequence files are:

1. Name (or whitespace)
2. Upstream flanking sequence (>= the number of upstream bases in the 5' scoring region)
3. Intron sequence
4. Downstream flanking sequence (>= the number of downstream bases in the 3' scoring region)

*Some additional bookkeeping information is included in the default reference sequences*; if supplying your own sequences, only the above columns are necessary.

```
HomSap-ENSG00000174444@ENST00000307961_3(9)      99.715  GGATGTTCTGATGCTGTTTGCTACCATGCATAATAGTCATGGGTTGGTATGTATGATGAAGCAGCTACAACTTTTATCTCTT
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

**Included matrices (v2.2.0):**
- U12-type AT-AC and GT-AG: 5' splice site, 3' splice site, and branch point
- U2-type GT-AG, GC-AG, and AT-AC: 5' splice site, 3' splice site, and branch point
- Branch point PWMs: 12 bp motifs (positions -9 to +2 relative to branch A) derived from CoLa-seq empirical branch point positions ([Zeng et al. 2022](https://doi.org/10.1016/j.molcel.2022.11.004))
- Each BPS PWM includes a `reference_offset` field indicating the array index of the branch point adenosine (position 0)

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