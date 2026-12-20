# The woman at Hvar and the infant at İznik

**The resemblance on chromosome 14 remains a lead. The evidence across the genome favors background sharing over a recent family relationship.** The original match of 10.5 centimorgans (cM) reappeared when we used the same archived alleles as the discovery screen. With the sequencing reads pooled for each person, the reconstruction found no stretch of at least 8 cM anywhere on the 22 autosomes. The evidence weighs especially strongly against a relationship through the fifth degree. More distant kinship remains unresolved.

## Why this pair matters

The woman in grave 3 at Hvar-Radošević on the Adriatic island of Hvar was about 30–40 years old. Archaeological context places the burial in 300–500 CE. In grave M7 near the southern gate of Nicaea, today's İznik in northwestern Anatolia, excavators found a female infant. Her direct radiocarbon date is 426–541 cal CE. The dates allow the two to have lived at the same time or generations apart. The published records identify the woman as I33811 and the infant as I14839. See [Zagorc and colleagues, Tables S1–S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11600397.1/NIHMS2034174-supplement-Supplementary_Tables.xlsx) and the [Southern Arc supplement, p. 64, Tables S1 and S3](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip).

The [Hvar study](https://doi.org/10.1007/s12520-024-02050-0) had already brought these two people together in a population comparison. The infant was one of the 26 people representing Roman and Byzantine western Anatolia in Table S5. That group alone could account for the woman's ancestry in one of the models in Table S8. Other models in Tables S7–S8 fit her with a Balkan reference alone or with mixtures. The published results leave several population histories open. Because the infant contributed to that comparison, the western Anatolian fit supplies no independent confirmation of a family tie.

The [search across 390 Balkan–Anatolian pairs](../05_balkans_anatolia/README.md) singled out a more specific possibility. Three choices of reference population produced the same chromosome 14 interval, from 71.5 to 82 cM. All three used the same sampled alleles. The transversion search and direct regional test failed to reproduce it. We examined the original public alignments for [Hvar](https://www.ebi.ac.uk/ena/browser/view/ERR15663635) and [İznik](https://www.ebi.ac.uk/ena/browser/view/ERR10043332) to test that position and look for evidence elsewhere.

## What remains on chromosome 14

The combined [read comparison](outputs/scans.tsv) used 64,626 spaced markers across the genome, including 222 in the proposed stretch. Both halves favored one shared copy over background. Of the total log likelihood ratio of +8.44, the second half supplied +6.41. The estimate remained positive with either regional reference. Doubling the minimum spacing between markers reduced it to +0.61. A separate test used transversions, changes less vulnerable to typical ancient DNA damage. Its 110 markers in the interval favored background at −2.32.

One set of five Hvar libraries, identified by the prefix S35031, yielded an 8 cM stretch at 74.5–82.5 cM. It overlapped 7.5 cM of the original proposal. The remaining Hvar library, S33811, contributed far fewer informative positions and gave no call on its own. Pooling the libraries produced no qualifying stretch. Covering the original 21 bins costs 10.525 score units under the primary settings and 8.525 in the most permissive run. The combined score of +8.44 fell just below even the lower cost. The [registered requirement](DESIGN.md) included at least 8 cM of overlap in the primary read reconstruction and overlapping transversion support.

Several observations give a reason to retain the location for future comparisons.

* At 2,103 [discovery markers](outputs/markers.tsv) covered in both people, the expected difference between two randomly sampled reads was 14.28%, compared with 15.46% elsewhere on chromosome 14 after matching the read depths and substitution class.
* At 314,874 [positions outside the full marker panel](outputs/off_panel.tsv), the pair differed at a rate of 4,005 per million positions inside the proposed stretch and 4,318 in the chromosome exterior. The corresponding transversion rates were 1,055 and 1,111. Both halves showed the reduction. Some of the decrease also appeared between different reads from the Hvar woman herself. Neighboring bases can share a sequencing molecule. These measurements come from the same libraries and provide limited independent evidence.

Two [individual positions](outputs/conflicts.tsv) complicate the case for one intact copy. The apparent genotypes are opposite homozygotes, so each person appears to have two copies of an allele absent in the other.

| Position on chromosome 14, GRCh37 | Genetic position | Hvar reads | İznik reads | Interpretation |
|---|---:|---:|---:|---|
| 77,209,431 | 72.54 cM | 6 T | 9 A | Additional transversion marker outside the discovery grid and before the library-specific call |
| 85,710,281 | 80.82 cM | 6 T | 7 C | Discovery marker inside the library-specific call |

Only 24 discovery markers and one additional marker in the interval allowed confident genotypes in both individuals. Neither conflict has ten reads in both people. At six reads, chance sampling can miss one allele of a heterozygote. All the Hvar reads at these two positions came from the S35031 set.

### How much could the reads reveal?

Inserting an intact shared copy at this exact location yielded at least 8 cM of overlap in 1,253 of 2,048 [simulations](outputs/power.tsv), or 61.2%. Failure to call the stretch therefore carries limited weight by itself. The observed all-marker score fell within the usual range for an inserted copy. None of the 2,048 simulated background scores exceeded it. The transversion score told a different story. Only 19 of 2,048 inserted copies scored as low as the observed pair on that test. Both regional references gave the same pattern.

The tests use different sets of spaced markers. The simulations assume a simple error model and independent draws at each marker. They also start at a position chosen for looking unusually similar in a much larger search. Their frequencies describe the behavior of the method at this position. They cannot supply a probability that the original match is real.

## What the family simulations resolve

We compared [31 models](outputs/fits.tsv) at the observed coverage using 8,192 simulated pairs per model. Under the primary reconstruction, pairs with only background sharing usually had **zero qualifying stretches**. Even among simulated third cousins, only about one in six gave that result.

| Model of the connection | Pairs with zero recovered stretches of at least 8 cM | Fraction |
|---|---:|---:|
| Background only | 7,800 of 8,192 | 95.2% |
| Second cousins, fifth degree | 9 of 8,192 | 0.11% |
| Second cousins once removed, sixth degree | 277 of 8,192 | 3.4% |
| Third cousins, seventh degree | 1,377 of 8,192 | 16.8% |

The [frequencies across all models](outputs/recovery.tsv) distinguish cases that the formal compatibility test groups together. With enough identical zero results, the distance to the 64th nearest simulation is zero. Every calibration example then ties or exceeds that distance, producing a compatibility score of 1.0. The background, sixth- and seventh-degree single connections and a double seventh-degree connection all qualified this way. In the [held-out comparisons](outputs/confusion.tsv), all 512 background examples also passed the third-cousin test. A passing score here gives little reason to assign a distant degree.

The single-allele version admitted only seventh-degree models and gave background a poor fit. Its background distribution reuses only 484 cross-region comparisons. Thirteen gave a stretch, just two of them shorter than 12 cM. One was 9 cM and the other 11 cM. The nearest-neighbor calculation is sensitive to that sparse distribution and the earlier selection for a match. The pooled reads carry the primary pedigree comparison because they retain evidence for both alternatives at a variable site.

Omitting additional background stretches or reducing the simulated error rate from 1% to 0.3% preserved the primary list of compatible models. Changing the entry cost preserved the same single-connection degrees. Restricting the test to transversions also admitted fifth-degree connections, consistent with reduced sensitivity at those markers.

### Checks against recorded families

The archive screen detected stretches in all six [positive comparisons](outputs/single.tsv). Applying the Hvar–İznik marker coverage to the [initial degree checks](outputs/controls.tsv) missed both Erfurt parent–child relationships and the recorded second-degree pair from Hvar. A [separate check](CHECKS.md) used each pair's own observed positions and reference frequencies. All five comparisons with recorded relationships then fit their documented degree or range. The Hvar second-degree fit was close to the 0.05 cutoff at 0.058. The sixth pair, Tàrrega–Erfurt, serves as a detection comparison. The [matched checks](outputs/matched.tsv) support calibrating each pair separately. These families share far more DNA than the proposed 10.5 cM interval.

## Consequence for the network

At [Sveta Ana](../03_interval_validation/README.md), recovering additional stretches on eight other chromosomes turned an initial lead into evidence of a family relationship. Here the additional evidence remains confined to part of the original location. A future comparison that independently recovers the same stretch in another person could clarify its history. The present results give no basis to place the woman and infant in a family tree or infer a direction of movement between Hvar and Nicaea.

The [earlier western signals](../05_balkans_anatolia/outputs/western.tsv) involved Hvar and Tàrrega on chromosome 2 and İznik and Erfurt on chromosome 9. Neither overlaps the chromosome 14 proposal. The Jewish network remains unchanged.

The [reproduction guide](REPRODUCTION.md) gives the controls, public inputs, checks, simulations and timing.
