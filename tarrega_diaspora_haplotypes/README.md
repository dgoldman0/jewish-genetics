# Tàrrega and modern chromosome matches

**Catalog and historical conclusions withdrawn on 22 December 2026.** All [six comparisons in four regions](outputs/locus_review.tsv) remain exploratory. The study found local similarities between observed alleles from the 1348 Tàrrega burials and particular chromosome copies in the 1000 Genomes Project. Whether the people in any group inherited one continuous segment from a common ancestor remains unresolved. These results cannot identify a route of migration, a conversion or the age of a person's ancestry.

This follow-up revisited candidates from the [closed Converso study](../converso_ibd_discovery/README.md). The review below supersedes the original interpretation in commit `8b82c7f`. The [design](DESIGN.md), four analysis scripts and [original tables](outputs/README.md) remain available for inspection. Treat their verdicts and carrier labels as historical output.

## What survives on chromosome 2

The clearest lead involves Tàrrega burial ROQ2 and Puerto Rican participant HG01191. The [earlier pairwise searches](../converso_ibd_discovery/README.md#the-most-informative-overlap) also implicated two modern reference samples, ItalyJew7 and Morocco_Jew_14. The common interval spans 237,577,306–240,217,116 base pairs on chromosome 2 of GRCh37, a [map distance](outputs/loci_map_crosscheck.tsv) of 5.048 centimorgans (cM).

The [observed Tàrrega alleles](outputs/loci_library_replication.tsv) disagree less often with the first estimated copy of HG01191's chromosome than with the second. Each ratio divides the local mismatch rate by the background rate for the same pair, averaged over both modern copies at sampled sites elsewhere on the chromosome.

| ROQ2 data | Observed sites | First copy | Second copy |
|---|---:|---:|---:|
| Whole-genome sequencing | 777 | 0.4145 | 0.6984 |
| Targeted capture | 771 | 0.3816 | 0.7063 |
| Merged calls | 777 | 0.3818 | 0.6668 |

The merged ratio for the first copy was 0.4028 at 123 transversions. The two libraries agree on the direction of the difference in all six primary comparisons. The analysis chose the favored copy from the merged observations, so the separate libraries check consistency in the same individuals. The reported zero conflicts at 1,084 sites for ROQ2 came from [imputed homozygotes](outputs/loci_extended_carriers.tsv) with genotype probability at least 0.99.

Across 318 [Behar panel markers](outputs/loci_pairwise_edges.tsv) in the inclusive interval, ItalyJew7 had zero homozygous calls incompatible with the first copy and Morocco_Jew_14 had one. The later interior comparison excluded the last base and counted only homozygous sites, giving zero conflicts at 216 and 218 sites respectively. At successive heterozygous sites the compatible allele can come from different copies. The pairwise table lacks a direct ItalyJew7–Morocco_Jew_14 comparison.

The [closest of the other 5,007 phased copies](outputs/loci_top_carriers_1000g.tsv) in the 1000 Genomes panel differed at 180 of 1,465 markers. This comparison counts every difference between two estimated copies. Its counts cannot be compared directly with the homozygous conflicts in the smaller Behar marker set.

The original catalog also proposed shorter matches to Tàrrega burial ROQ4 and Erfurt burial I14739.AG. Across the interior, ROQ4 had 29 conflicts at 1,028 imputed homozygous sites and I14739.AG had 20 at 824 sites. Their shorter reported matches depend on how endpoints were selected.

## Why the four-person claim remains open

The chromosome 2 pilot produced scores before the five criteria were written. The [pilot record](outputs/chr2_pilot_comparisons.tsv) includes an additional comparison outside those criteria. Could all three modern individuals share a copy independently of ROQ2? The log likelihood ratio favoring four-way sharing over this alternative was +17.52 at all 158 sites, +2.35 at 52 sites spaced at least 0.05 cM apart and −1.62 at 30 transversions. The last value favors the modern-only explanation under this model. These exploratory scores have no calibrated error rate. The pilot excluded position 240,217,116. The [later run included it](audit_four_loci.py#L604) and omitted this comparison from the saved results.

The second criterion required the four-way model to beat each of four alternatives by more than 5 log likelihood units at spaced markers and by more than zero at transversions. The [scoring function](audit_four_loci.py#L291-L298) computed all four. The [decision and export code](audit_four_loci.py#L870-L903) used just five of the eight required scores.

| Alternative in the design | Spaced markers | Transversions |
|---|---:|---:|
| ROQ2 matches different people on opposite copies | +44.17 | +32.16 |
| HG01191 matches different people on opposite copies | +49.24 | +19.95 |
| HG01191 is independent of the other three people | +22.95 | Missing |
| All four people are independent | Missing | Missing |

The [original summary](outputs/loci_summary.tsv) reports `PASS_ALL_5_GATES` for this comparison. The three missing scores leave the second criterion unresolved. The pilot scores for full independence (+33.24 and +16.52) belong to the earlier interval.

The third criterion required a continuous copy with no switches in 500-kilobase bins. The program saved [bin counts](outputs/loci_binned_profiles.tsv), then decided from an imputed span, map distances and a conflict count. It never tested for switching in the bins. Its span calculation can also include the very marker that ends a match.

## Other candidates

The [original summary](outputs/loci_summary.tsv) recorded failures for the five other comparisons. Each failed the check for a compatible living Jewish reference in the interval scored. The threshold allowed at most one incompatible homozygote.

| Chromosome | Modern participant and primary burial | Further observations and limits |
|---|---|---|
| 1 | HG01174 and ROQ2 | Including ROQ13, the score against the better of the two opposite-copy explanations in the burials was +4.41 at spaced markers, below the required +5. |
| 1 | HG01070 and ROQ2 | The corresponding score was +4.46. The reported 3.21 cM span also fell below 4 cM. |
| 1 | HG01311 and ROQ4 | The mismatch ratio was 0.503 at 3,337 observed sites. The joint test was unavailable and the span criterion failed. The reported 12.62 cM cannot be assigned to one inherited copy. |
| 3 | HG01979 and ROQ2 | The closest Jewish reference in the Behar panel had five conflicts. The design specified 93.91–104.87 million bases. The run used 93.97–103.84 million and later ended at 103.30 million. |
| 7 | HG01136 and ROQ3 | The closest Jewish reference in the Behar panel had eight conflicts. The design specified 118.63–130.96 million bases. The run used 122.01–130.67 million and later restricted the interval to 123.00–130.50 million. |

The [shorter intervals](audit_gse21248_and_extended.py#L336-L343) on chromosomes 3 and 7 were examined after seeing the mismatches. Their lower conflict counts describe selected portions of the original comparisons.

## Segment detection and ancestry timing

Two synthetic examples reproduce errors in the archived code. Their effect on the number and lengths of real matches remains unknown.

* The [span calculation](audit_four_loci.py#L727-L741) cuts immediately after a conflict and counts that marker in the preceding span. With 21 markers spaced 0.5 cM apart and a conflict only at the middle marker, it reports 5.0 cM including the conflict. The longest clear run on either side spans 4.5 cM. The [extension analysis](audit_gse21248_and_extended.py#L280-L334) uses the same boundary rule for medieval and Behar samples. A reported span can also extend beyond the interval under test.
* The [genome-wide search](audit_genomewide_and_gse21248.py#L108-L143) allowed one conflict over at least 5 cM and 150 markers. A gap-free block of 500 markers spanning 6 cM produced no interval with zero conflicts and the entire interval with one conflict. The loop requires a conflict to enter the search. Missing genotypes can also contribute to the marker count.

All 47 [saved intervals](outputs/genomewide_phased_jewish_segments.tsv) have one conflict in the initial pair. The stricter filter retained 46. The [17-person summary](outputs/genomewide_carrier_summary.tsv) includes three intervals each for HG01191, HG01979 and HG01136, and 14 for Finnish participant HG00181. The [script](audit_genomewide_and_gse21248.py#L63) assigned HG00181 the role of a recent Ashkenazi benchmark. The study provides no independent ancestry date for that individual or calibration of these counts against known generations. The counts establish neither Jewish specificity nor a distinction between recent and older ancestry.

## What the other panels showed

The [GSE21248 array screen](outputs/gse21248_locus_screen.tsv) retained the ten closest of 100 participants for each comparison. The minimum was 20 conflicts. This search found no close match under the one-conflict rule. Sensitivity to a shared copy in that panel remains unknown.

The Allen Ancient DNA Resource screen covered five intervals, with [1,974 to 2,270 people scored per interval](outputs/aadr_mediterranean_region_summary.tsv). Its [own rule](audit_aadr_mediterranean.py#L357-L364) required a log likelihood ratio of at least 20, a mismatch ratio no greater than 0.65 and a positive transversion score. [Six samples met it](outputs/ancient_screen_flags.tsv), including five that predate the Middle Ages.

| Chromosome and target | Samples meeting the rule |
|---|---|
| 2, HG01191 | France, I15028.AG |
| 1, HG01174 | Portugal, DolmenAnsiao96B.SG |
| 1, HG01311 | None |
| 3, HG01979, shortened interval | Medieval Erfurt, I13870.AG |
| 7, HG01136, shortened interval | Spain, I10287.AG · Tunisia, I24032.AG · France, 2H07.SG |

The screen measures local allele similarity. It cannot demonstrate continuous inheritance in any of the six people or establish a medieval origin by excluding earlier sharing. The chromosome 1 comparison for HG01070 had no ancient panel screen.

## Checking the record

Run `python3 -B tarrega_diaspora_haplotypes/verify.py` from the repository root. The [record audit](outputs/README.md) checks file integrity, the status of each comparison, library results and screening counts. No genomes were rescored for this review.

The study used custom searches and scores. Reading imputed genotypes prepared for ancIBD supplies no independent segment call. The [toolkit proposal](../converso_ibd_discovery/TOOLKIT_IDEA.md) describes how to evaluate existing callers and Genetic Kinship against known transmissions before testing what a new method adds. These six examples have no known inheritance labels.
