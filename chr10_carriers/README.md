# Recognizing a shared chromosome 10 segment across medieval cemeteries

**Starting with any two of the three known carriers, the search ranked the third person first.** The earlier [survey of 2,042 records](../diaspora_survey/README.md) measured all three pairs. [None passed its joint segment test](outputs/prior_pairs.tsv). The targeted search recovered the three people from their observed alleles. No additional person met the full test.

The change in what we can ask matters most at Tàrrega. Two people buried at Erfurt, I13862 and I14738, provided enough information to recognize ROQ4 from the July 1348 mass grave in Catalonia. Repeating the search with ROQ4 and either Erfurt person picked out the other person at Erfurt. The link between these communities gave us a way to look for a particular inherited stretch even when a general search for relatives missed each pair.

## What the two people tell us about the third

At a position where one carrier has the same allele on both chromosome copies, that allele must be on the shared copy. The other carrier can fix the allele at some of the remaining positions. The [earlier three-person analysis](../medieval_jewish_kinship/README.md) placed the overlap at 79,258,451–92,472,343 base pairs on chromosome 10 of the GRCh37 human reference genome, about 16.4 centimorgans of genetic distance. We kept those boundaries and [reconstructed the alleles afresh](outputs/templates.tsv) from each pair.

The survey typically records one allele per position. That allele can come from either chromosome. A carrier should therefore match the reconstruction more often than comparable people do, with some mismatches even across an intact copy. We estimated ordinary agreement from the survey's genetic groups fitted with chromosome 10 withheld, matching on assay and local marker count and using one representative per inferred family. We ranked agreement first on transitions and checked the result on transversions, which are less sensitive to common ancient DNA damage.

| Person withheld | Survey data | Observed markers | Transition rank | Transversion rank | Combined rank |
|---|---|---:|---:|---:|---:|
| ROQ4, Tàrrega | Mixed capture and shotgun | 1,964 | 1 | 10 | 1 of 1,685 |
| I13862, Erfurt | Capture | 1,549 | 1 | 4 | 1 of 1,679 |
| I14738, Erfurt | Shotgun | 2,184 | 1 | 7 | 1 of 1,693 |

Each [withheld person](outputs/withheld.tsv) also ranked first on transversions among their own 83–100 matched comparisons. The earlier reconstruction used capture data for I14738. Neither assay of that burial helped select alleles in the trial that withheld I14738. The separate diploid checks found zero incompatible homozygotes at 3,466–3,532 confidently typed positions per person.

All three people contributed to the original choice of interval. The trials reuse the earlier imputation and overlap in their training data. They demonstrate recognition within this known example. The ability to find a previously unknown family remains open.

## Looking for a fourth carrier

The original three-person reconstruction yielded 3,740 fixed alleles again. Of these, 2,217 aligned to unambiguous survey markers, including 418 transversions. The [earlier comparison](../medieval_jewish_kinship/outputs/stage3c_chr10_haplotype_carriers.tsv) covered 47 people represented here, including the three carriers. The remaining 1,995 archive records represented 1,987 additional people under the [survey identity review](../diaspora_survey/outputs/raw_identity.tsv). We set aside 21 with damage flags, six with possible file mismatches and 311 more with inadequate observations.

Of **1,649 eligible additional people**, three passed the first filter. They came from Ląd in Poland, Halikarnassos in Anatolia and Lilybaeum in Sicily. In each case the transversions favored ordinary background sharing, as did the second half of the interval. All 44 earlier comparators also fell short. The [screen](outputs/screen.tsv) retains the measurements for every record.

The leading combined score belonged to PCA0334 from Ostrów Lednicki in Poland, dated archaeologically to 1000–1200 CE. Only 250 markers contributed. Two matched comparisons ranked higher on transitions. The transition score also changed direction when we used only alleles fixed by at least two of the three trainers. A check on 28 further markers favored ordinary sharing.

### How much weight to give a shorter match

Six people passed the test on one half of the interval. The strongest first-half score belonged to R6769 from Naissus in present-day Serbia, dated to 26–126 CE. This person also fell close to a medieval Jewish comparison group in an [earlier population analysis](../medieval_jewish_kinship/outputs/stage4a_ancestry_profile.tsv). That combination gave a reason to examine the segment carefully. The score concentrated in the first quarter, and 107 additional first-half markers favored background sharing.

We repeated the search with [100 other chromosome copies](outputs/reference.tsv) from the European subset of the 1000 Genomes reference panel. In 91 searches, at least six people matched on one half. In 62 searches the best combined score equaled or exceeded the Polish result. Even a whole-interval nomination occurred in 48 searches. Reference chromosomes can share ancestry with the people in the survey. These figures describe how often the screen produces leads across different targets. They cannot assign a false-positive probability to an individual.

The [secondary check](FOLLOWUP.md) used positions from the larger imputation file that were absent from the original 5,987-site panel. Three of the six partial signals remained positive overall on their respective halves. For all six, the extra transversions favored background sharing. Among the near misses, COL11 from France showed positive support on 46 additional markers after failing the original transition and second-half tests.

These extra positions share the original samples and the same linked chromosome region. They also gave a negative combined score for ROQ4 in the withheld trial. The [review table](outputs/review.tsv) preserves the mixed evidence. The [archive check](outputs/context.tsv) found no second assay under the same identifiers or existing historical diploid results for these leads in the two imputation panels examined.

## Where the search loses people

When we randomly retained only 250 observations for each known carrier, the search recovered them in 247 of 300 trials. Of the 53 misses, 15 lacked enough transversions or observations in a quarter to qualify. At 500 markers the search recovered 281 of 300 and at 1,000 markers, 299 of 300. Separately, inserting one matching copy into the observed backgrounds of eligible additional people yielded 32,319 recoveries in 32,980 simulations. Both [recovery experiments](outputs/recovery.tsv) assume the full stretch survives. Shorter surviving fragments pose a different problem.

Three people below the coverage cutoff met the other score conditions. They had only 65–86 markers. The Venosa burial VEN021 had just four more usable positions, including one transversion. Waiving the coverage cutoff for the query produced at least three such cases in 90 of the 100 comparison searches. These observations remain unresolved.

The result gives the network a practical use. Each well-supported overlap can supply a new target for searching the same sparse records. The most informative next test would freeze a second interval before revealing the identity of another carrier from an independently studied family. This search leaves the network unchanged. It gives no basis for assigning a pedigree, a migration route or a religious affiliation to anyone in the comparison set.

The [registered design](DESIGN.md), [source manifest](outputs/inputs.tsv) and [reproduction guide](REPRODUCE.md) document the input checks, scoring and limits.
