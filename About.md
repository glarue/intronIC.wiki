## About

`intronIC` was created by Graham Larue during his PhD at UC Merced to provide a customizable, open-source method for identifying minor (U12-type) spliceosomal introns from annotated intron sequences.

### Background

Minor introns usually represent ~0.5% (at most) of a given genome's introns, and contain distinct splicing motifs which make them amenable to bioinformatic identification. Despite their rarity, U12-type introns are:

- **Functionally important**: Genes containing U12-type introns are often involved in essential cellular processes
- **Evolutionarily conserved**: Present in most eukaryotic lineages, with documented losses in nematodes, some fungi, and certain protists

### Why intronIC?

Earlier minor intron resources ([U12DB](http://genome.crg.es/datasets/u12/), [SpliceRack](http://katahdin.mssm.edu/splice/splice_matrix.cgi?database=spliceNew), [ERISdb](https://genome.ku.dk/resources/erisdb/), etc.), while important contributions to the field, are static by design. These databases:

- Are not updated with new genome releases
- Are based on older genome annotations
- Are limited to pre-selected species
- Use heuristic classification criteria

`intronIC` addresses these limitations by:

- Working with any genome + annotation
- Using well-established SVM classification with a pretrained model
- Producing interpretable probability scores
- Supporting custom model training for specialized use cases
- Providing extensive metadata for downstream analysis
- Being regularly updated with algorithm improvements

### Classification approach

`intronIC` relegates the "how U12-like" question to a support vector machine (SVM) ensemble. The bundled v2.7 default is a two-pass RBF-kernel SVM pipeline trained on a multi-species corpus: a first-pass cluster-aware ensemble (`v4_aug`) bootstraps per-species U12/U2 mode estimates, and a second-pass mode-separation ensemble (`v5_modesep_aug`) re-scores eligible introns after recalibrating each species' motif features against its own modes. A continuous per-intron discount then writes the final `adjusted_score` calling column. The pipeline:

- Learns a non-linear decision boundary from curated reference data
- Produces probability scores (0-100%) via isotonic calibration (with Platt scaling as the cross-validated fallback)
- Uses balanced class weights to handle extreme class imbalance (~0.5% U12)
- Provides interpretable z-scores for the three key motifs

This avoids arbitrary score thresholds and provides probabilistic classifications that researchers can interpret based on their specific needs (e.g., high-confidence predictions for experimental validation vs. comprehensive catalogs).

### Metadata and bookkeeping

`intronIC` performs extensive bookkeeping during intron collection, resulting in useful metadata including:

- Parent gene/transcript identifiers
- Ordinal intron index within transcript
- Intron phase (position relative to codon boundary)
- Fractional position within transcript
- Terminal dinucleotides and motif sequences

This information, which is otherwise non-trivial to acquire, enables downstream analyses of U12-type intron distribution, positional biases, and evolutionary patterns.

### Citation

If you use `intronIC` in your research, please cite:

> Moyer DC, Larue GE, Hershberger CE, Roy SW, Padgett RA. (2020) Comprehensive database and evolutionary dynamics of U12-type introns. *Nucleic Acids Research* 48(13):7066–7078. [doi:10.1093/nar/gkaa464](https://doi.org/10.1093/nar/gkaa464)

### License

`intronIC` is released under the [GNU General Public License v3.0](https://github.com/glarue/intronIC/blob/main/LICENSE).

### Related Resources

- **[Where the Minor Things Are](https://www.introns.info/WtMTA)** — More recent intron database based on `intronIC` (published in [Larue & Roy 2023](https://doi.org/10.1093/nar/gkad797))
- **[MIDB](https://midb.pnb.uconn.edu/)** — Minor Intron Database (published in original `intronIC` [paper](https://doi.org/10.1093/nar/gkaa464))
- **[U12DB](https://genome.crg.es/cgi-bin/u12db/u12db.cgi)** — One of the first U12-type intron databases ([Alioto 2007](https://doi.org/10.1093/nar/gkl842))
- **SpliceRack** — Another early splice site/minor intron database ([Sheth et al. 2006](https://doi.org/10.1093/nar/gkj456)); appears to no longer be maintained/available.
