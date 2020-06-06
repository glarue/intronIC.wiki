# Overview

`intronIC` has two primary uses, both of which require a genome and corresponding annotation file (or BED file of intron coordinates):

1. Score all annotated introns against expectations for U12 introns, and classify introns as either U2- or U12-type using a support-vector machine (SVM)-based approach.
2. Retrieve all annotated intron sequences and associated metadata (using the `-s` flag).

See [Quick start](Quick-start) for instructions on getting set up and checking your installation on test data.

By default, introns with probability scores >90% are classified as U12-type (which means a relative score >0). This score threshold is likely to be conservative for most species, which hopefully means relatively few false-positives but possibly some number of false-negatives. One useful sanity check can be to examine the `plot.scatter.iic.png` and `plot.hex.iic.png` figures by eye to see whether there is clear separation between putative intron types.

Importantly, by default `intronIC` _only processes introns with unique coordinates from the longest annotated isoform for each gene_ (though this behavior is adjustable). Therefore, the same intron from multiple isoforms will only be included once, and named based upon the longest isoform. See [Training data and PWMs](Training-data-and-PWMs) and [Data filtering notes](Data-filtering-notes) for additional caveats.

`intronIC` should be able to process most annotations (even kinda crappy ones) provided they roughly adhere to [GFF3/GTF](https://en.wikipedia.org/wiki/General_feature_format) formatting standards, and produces a set of output files described in detail below. At a high level, it works by aggregating all of the CDS/exon sequences under their parent transcripts and/or genes based on the parent-child relationships given by the last column in the annotation file.

Then, assuming the scoring mode is being used, it will score the introns against configurable position-weight matrices and reference introns, feed that information into an SVM training and optimization routine, and output a set of files containing intron sequences and score information.

A typical default scoring run, which will use both `CDS` and `exon` features to define introns, and will include introns with non-canonical splice boundaries, might go like this:

`intronIC -g {genome} -a {annotation} -n {binomial_name}`

To concretize with real file names:

`intronIC -g Homo_sapiens.Chr19.Ensembl_91.fa.gz -a Homo_sapiens.Chr19.Ensembl_91.gff3.gz -n homo_sapiens`

## A note on the `-n` (name) argument

By default, `intronIC` expects names in binomial (genus, species) form separated by a non-alphanumeric character, e.g. 'homo_sapiens', 'homo.sapiens', etc. `intronIC` then formats that name internally into a tag that it uses to label all output intron IDs, ignoring anything past the second non-alphanumeric character.

Output *files*, on the other hand, are named using the full name supplied via `-n`. If you'd prefer to have it leave whatever argument you supply to `-n` unmodified, use the `--na` flag.

If you are running multiple versions of the same species and would like to keep the same species abbreviations in the output intron data, simply add a tag to the end of the name, e.g. "homo_sapiens.v2"; the tags within files will be consistent ("HomSap"), but the file names across runs will be distinct.
