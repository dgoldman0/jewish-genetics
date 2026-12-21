# A fourth modern participant on Erfurt chromosome 6

Three modern pairs cover the same eight centimorgans on chromosome 6. At every position compared, each participant could carry the allele inferred to have come from the father of the boy in grave 50. **All three pairs include B0019.** The [original network comparison](README.md#where-the-network-added-information) found two of them through the Erfurt burial I14741. Inspecting the full register of modern pairs added B0136, a third partner of B0019. This is a retrospective observation at a selected interval.

## How the fourth person came into view

The boy and his mother let us distinguish some of his paternal and maternal alleles. Two other people at Erfurt, I14741 and I14851, already shared a measured chromosome 6 segment. Where their search windows overlap, from 33 to 41 centimorgans (cM), both people's imputed genotypes permit the boy's paternal allele at all 716 jointly observed positions. At 39 of them at least one person lacks the maternal allele.

The [original intersection test](OVERLAPS.md) started from modern pairs with a historical entry at one end of a measured medieval link. Both pairs it found here had entries for I14741. For each pair, the two modern and two medieval people had observations in common at 56 positions. Eight distinguished the parents in favor of the father, including one transversion. The two pairs contribute one location to the [tally of distinct locations](outputs/intersections.tsv).

We then asked which modern pairs covered the whole interval, regardless of their historical matches. Among **57 Bray pairs involving 92 people**, three pairs were compatible with the inferred paternal allele at every position in both people. The table shows the earlier 12 cM windows and their historical screening results. The compatibility comparison covers only their common 33–41 cM interval.

| Modern pair | Register ID | Original window (cM) | Historical matches in the earlier full search |
|---|---|---:|---|
| B0014 and B0019 | S14879 | 29–41 | I14741 at Erfurt |
| B0019 and B0210 | S14880 | 29–41 | I14741 and the boy in grave 50 at Erfurt |
| B0019 and B0136 | S14925 | 33–45 | A181025 at Hajdúnánás, Hungary |

The third pair had no Erfurt entry. Its earlier match with the Hungarian burial, dated 350–450 CE, covered a window extending four centimorgans beyond the shared interval. Whether the Hungarian observations support the paternal alleles within the eight centimorgans requires its own test. The earlier match supplies no demonstrated line of transmission between Hungary and Erfurt.

## What the overlap can tell us

Six of [467 Bray participants](outputs/bray.tsv) had no incompatible genotype at this location. The four in the table each had calls at all 101 positions. The other two were B0181 with 101 calls and B0374 with 100. Of the four connected people, only B0014 [passed the individual window screen](outputs/passes.tsv) for the paternal copy in either of these two windows. The modern pair records therefore identify comparisons that individual screening alone would have missed at this location.

The 101 positions include only 20 where the parental alleles differ. For B0136, nine genotypes permit only the paternal allele and 92 permit either parental contribution. None of the 12 transversions distinguishes the parents in that participant. The three pairs reuse B0019 and the same interval. They provide one cluster for follow-up. Comparing each position separately allows the matching allele to switch between a person's two chromosome copies.

The [Study 17 design](../../erfurt_chromosome6/17_erfurt_phase/DESIGN.md) specifies how to test one fixed copy per person, examine additional markers, compare partners without B0019 and assess the Hungarian burial separately. This observation leaves the original placement counts, parental assignments and network unchanged.

## Reproducing the comparison

Use the 41,315 modern pair windows in `all.tsv` identified by [Study 8's checksum](../../modern_placement/08_single_seed/outputs/modern_lock.tsv). Select Bray pairs (`grid = BB`) on chromosome 6 with start ≤ 33 cM and end ≥ 41 cM. The two qualifying windows are W0292 and W0293. Keep distinct unordered pairs and count distinct participants separately. The common interval uses 33 ≤ cM < 41, with observed GRCh37 markers from 16,369,767 through 21,971,326.

Join both participant identifiers to the [Bray counts](outputs/bray.tsv) from Study 16 revision `106b6f0`. Require the all-marker row and zero in `against_f` for each person, retaining the number typed. Compare the original pair identifiers with the [full historical screen](https://github.com/dgoldman0/adna-cross-site-kinship/blob/55a7070a9353e8bbc1eb403e4961be6c944020a4/12_modern_network/outputs/entries.tsv) and the [Erfurt intersections](outputs/linked.tsv). Restricting the initial search to those intersections would omit the adjacent window containing B0136.
