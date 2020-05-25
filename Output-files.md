# Output files

`intronIC` will automatically generate a set of output files. A brief description of the contents of each file follows (numbered lists represent the columns within each file).

## `annotation.iic`

If putatively misannotated introns are found, `intronIC` will correct their coordinates by adjusting the features that define them in this file. These entries will contain a 'shift' tag that indicates the change made to either their start or stop coordinate (or both).

## `demoted.iic`

Scoring information for putative U12s whose scores fell below the threshold after their boundaries were switched to GT-AG (as a check to avoid scoring non-canonical introns as U12-type by way of superficial similarities to U12-type motifs):

1. label
2. initial score (with five and bp scores in parentheses), followed by reduced score after boundary switching

## `dupe_map.iic`

A mapping table of unique, scored intron labels and their corresponding duplicate intron labels:

1. scored intron label
2. duplicate intron label

## `introns.iic`

All of the annotated intron sequences, including any introns not meeting scoring criteria (e.g. too short, including non-ATCG characters in scoring regions, etc.; including duplicate introns if `-d`):

1. label (without score)
2. score (or '`-`' if run with `-s`)
3. upstream (5′ exon) sequence (200 nt by default)
4. intron sequence
5. downstream (3′ exon) sequence (200 nt by default)

## `bed.iic`

A BED format file of intron coorindates with U12 probabilty scores and labels:

1. genomic region (e.g. 'chr1')
2. start coordinate (0-indexed)
3. stop coordinate (1-indexed)
4. label (including rounded score in label)
5. U12 probability score
6. strand

## `log.iic`

A log of all of the information generated during operation, including total number of introns processed, omitted, etc., and total number of U12 introns identified.

## `pwms.iic`

A FASTA file of the PWMs used, including those built from the experimental dataset.

## `meta.iic`

A hodgepodge of other intron data (ordered by increasing U12 score):

1. intron label
2. relative score based upon score threshold (U12-type: >0)
3. terminal dinucleotides (e.g. 'GT-AG', 'AT-AC')
4. intron motif string (5', BPS, 3')
5. BPS location in relation to the 3' end of the intron
6. intron length
7. parent transcript
8. parent gene
9. ordinal intron position in transcript
10. total introns in transcript
11. fractional position of intron in transcript as a percentage of the coding length, e.g. 50.0 for an intron that interrupts the coding sequence between codons 15 and 16 out of 30.
12. intron phase
13. binary classification made by the classifier ('u12' or 'u2'), which may include many lower-probability U12-type introns

## `score_info.iic`

Various scoring information (in order of increasing score).

1. intron label
2. relative score (maximum precision); U2 <= 0 < U12
3. SVM-assigned U12 probability score (0-100) (averaged across `N` SVM classifiers if `--subsample_n N`)
4. 5′ sequence used for scoring
5. 5′ raw score
6. 5′ z-score
7. branch point sequence used for scoring
8. branch point raw score
9. branch point z-score
10. 3' sequence used for scoring
11. 3' raw score
12. 3' z-score
13. distance from hyperplane, e.g. the raw classifier output prior to scikit-learn's implementation of [Platt scaling](https://en.wikipedia.org/wiki/Platt_scaling) to convert distances to probabilities