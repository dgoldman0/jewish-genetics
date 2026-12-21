# Starting a backward search from one modern person

**One public participant can start the search.** The model finds other people who may share a stretch of DNA with that participant, looks for the pattern in dated burials and follows matches through the existing medieval network. For **278 of 1,916** starting people, at least one earlier candidate appeared only through a member of the Erfurt or Tàrrega network.

The strongest limit emerged when we followed the medieval relatives. From **593** modern starting people we could follow at least two consecutive medieval connections that passed both archived checks. In **none** of those searches did four centimorgans of the starting stretch survive across both connections. A person can help us find another part of a family through a chromosome they inherited from a different relative. The further we follow people in this way, the more important it becomes to track which part of their DNA led us there.

## What a single starting person changes

Take the [worked example](outputs/example_summary.tsv), an anonymous participant in the Bray study recorded here as B0010. The search compared this person with each of the other 1,915 participants. It found 96 possible partners across 107 intervals. Four medieval people in the network qualified, and the wider historical search produced 11 distinct [comparisons to check](outputs/example_queue.tsv).

On chromosome 1, B0010 and another Bray participant, B0400, suggested a stretch that matched a person buried at Erfurt, I14736. That burial in turn led to I26752, buried at Osijek in present-day Croatia around 200–300 CE. We compared the two burials at [519 positions absent from both modern arrays](outputs/example_earlier.tsv) on that interval. Agreement exceeded the background prediction across those markers and separately across the 93 transversions, a class of changes less susceptible to ancient DNA damage. The Osijek burial fell below the direct modern threshold on this stretch. We knew this example before the test and recovered it from either starting person.

Changing partners changes what we can see. With B0433 as the partner, B0010 also reached the Osijek burial [directly on chromosome 13](outputs/example_hits.tsv). Erfurt supplied a second lead on a different chromosome. Counting the Osijek burial as an additional person would overstate what the historical step contributed.

We made the same [comparison across all partners and chromosomes](outputs/gain.tsv) for each modern participant. Of the 300 who reached an earlier burial through one of the 26 medieval people, 283 reached at least one burial absent from all their direct matches. For 278, at least one of these earlier people also escaped every search through an intermediate burial outside the 26. These are additional candidates under the tested search rules. Their relationships await independent checks.

## Where the original Tàrrega–Erfurt pair appears

One [chromosome 1 result](outputs/continuity.tsv) brings us back to ROQ7, from the July 1348 mass grave at Tàrrega, and I14852, individually buried in Erfurt's communal Jewish cemetery. Two Bray participants, B0124 and B0417, led to both of them. Starting afresh from either modern participant [reproduced the result](outputs/trace.tsv). The two searches describe one modern pair.

The modern window extends from 87 to 99 centimorgans, a measure of genetic distance. The medieval segment extends from 90.3504 to 103.6233 centimorgans. It passed the [first check](../../historical_network/06_replay/outputs/check.tsv) and the [reserved audit](../../historical_network/06_replay/outputs/audit.tsv) on the same segment, identified by the source row number 64 in both tables. The four people therefore have a candidate overlap of **8.65 centimorgans**. Both burials passed the modern comparison on each half of the full window, including the transversion check. The [quality register](../04_backward/outputs/quality.tsv) retains a mitochondrial review warning for I14852. An X-chromosome contamination estimate was unavailable for ROQ7.

We singled out this case after seeing the results. Forty-three modern pairs contributed a start on this window. The medieval checks evaluate the relationship between the two burials. The modern comparison uses some of the same historical observations, and the modern arrays leave open which alleles lie together on a chromosome. Establishing a shared copy across all four people would require a further test.

Across the network, 18 qualifying search directions reduced to 14 modern pairs involving 19 people, five medieval pairs and **seven distinct windows**. Every example covered just one medieval connection. The [list of seven](outputs/continuity.tsv) retains the repeated partners and opposite directions. All 19 participants came from the exploratory Bray panel.

## Who gets a chance to enter

The [earlier search](../04_backward/README.md) deliberately limited how many modern pairs could represent each location and population category. That protected the comparison from frequently repeated stretches. A participant could have a useful partner and still lose that opportunity in the sample. We kept the original thresholds and close-pair exclusions, removed overlapping intervals within each pair and kept all 41,315 surviving starts. We selected them using the modern DNA alone.

We then searched [5,137 eligible historical people](../04_backward/outputs/quality.tsv) with mean dates from 500 BCE to 1827 CE. Across that wider sample, 1,520 modern participants had a two-half match and 1,106 reached an earlier candidate through a historical match. The narrower comparison below asks how often one of the 26 people with archived medieval checks could play that role. Both columns use the same criteria for entry.

| Result per starting person | Earlier 5,120 starts | All 41,315 starts |
| --- | ---: | ---: |
| At least one modern partner | 1,442 | 1,687 |
| Qualified match to an Erfurt or Tàrrega network member | 154 | 619 |
| Earlier candidate through that member | 22 | 300 |

Opening more intervals increased the number of leads. The two searches had different numbers of opportunities, so these counts give no measure of accuracy. Of the 1,916 people, 229 had no qualifying partner. Among those with one to four partners, 27 of 656 reached the medieval network. Among those with at least 50 partners, 465 of 469 did. The [two public panels](outputs/reach.tsv) differ in population composition and marker coverage. The median was three partners in the wider Behar panel and 99 in the Ashkenazi Bray panel. Of 619 people entering the network, 464 came from Bray. The new grid passed its alignment check, and we retain Bray's exploratory status after the [earlier calibration result](../../jewish_founder_populations/01_founder_ancestry/README.md). Search success gives no estimate of an individual's ancestry.

We also asked whether finding agreement on the first half helped predict agreement on the second across the additional 36,195 starts. We counted 57,435 two-half matches against an expected 42,376 after exchanging second halves among historical people of similar coverage, period, country and assay. Adding locality left 42,047 against 35,100 in the smaller eligible set. These [expected counts](outputs/exchange.tsv) are exact averages under reassignment. Overlapping windows, repeated people and population structure can all contribute. The comparison covers the whole historical sample and gives no probability for any particular route.

## How far the evidence travels

The search has two ways to continue. One stays on the same interval and uses an intermediate burial to test a candidate from an earlier date band at additional markers. It stops after this step. The other uses the [archived network](../../historical_network/06_replay/README.md) to select up to two comparisons per round for three rounds. Only a passed check permits the next round to search from a new person. Dates can tie within the medieval network. Ordering by mean dates also permits overlapping lifetimes.

With the same allowance of six checks per medieval starting person, following checked matches raised the number of [supported routes between distinct starting and ending people](outputs/depth.tsv) from 65 to 84. We counted each direction once across modern windows. Holding the search at the original burial produced 20 requests meeting the same-window criterion, compared with 18 after expansion and 18 with additional weighting of the shared interval. The [counts](outputs/policies.tsv) include repeated requests from different modern pairs. Expansion helped find people. We saw no corresponding gain in following a particular stretch of DNA.

For the earlier-date search, [396 routes through the medieval network](outputs/anchor_paths.tsv) reduce to **287 burial-pair and window comparisons** involving 23 medieval people, 259 earlier people and 277 distinct historical pairs. Neighboring windows still overlap. Of the 287 comparisons, 201 had fewer than five usable historical peers, including all 71 through Tàrrega. The [review table](outputs/review.tsv) keeps every proposed comparison pending, with the interval, assay, dating, review flags and supporting starts. These are appropriate targets for an independent relationship study. The model has used only the archived measurements. Existing forecasts remain sealed.

[Run a search and reproduce the checks](REPRODUCE.md) · [Read the registered design](DESIGN.md) · [Inspect public sources and checksums](outputs/inputs.tsv)
