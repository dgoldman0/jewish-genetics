# A chromosome 3 lead between Qornet ed-Deir and Erfurt

**The two proposals concern one region. Neither had received an independent read check.** The earlier regional scan found no segment there. With the markers available for these two women, that scan missed about three quarters of simulated shared copies spanning the common eight centimorgans. A targeted test on additional markers now gives weak, inconsistent evidence. The pair remains open.

## How two searches reached the same woman

[Haber and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC6506814/) dated QED-7, a woman buried at Qornet ed-Deir in Mount Lebanon, to 237–389 CE. In [a search across 21 autosomes](../14_independent_search/README.md), she ranked first among 1,212 earlier people for both a woman buried at Venosa in southern Italy and an infant buried at İznik in Ottoman Anatolia. That search excluded chromosome 18. It retained chromosome 3 and assessed resemblance across the genome.

An earlier search began with modern people. Four pairs drawn from six participants led to the same two ancient genomes on chromosome 3. The more recent genome, I14741, belonged to a young woman associated with grave 13 at Erfurt's medieval Jewish cemetery. Her direct date is 1285–1389 CE. The [excavation record](../07_erfurt_zeytinliada/outputs/burials.tsv) flags a possible stray find. Even the nearest ends of the published date ranges are 896 years apart. [Waldman and colleagues](https://doi.org/10.1016/j.cell.2022.11.002) describe the cemetery and sample context.

The [original search](../../modern_placement/08_single_seed/outputs/review.tsv) compared the ancient genomes directly at positions absent from both modern arrays. One modern pair led to 57–69 centimorgans (cM) and three led to 61–73 cM. Repeated starts gave identical ancient scores within a window. The two windows shared 626 of their 881 and 777 historical markers. The two eligible historical peers included I14741 herself. Only one other person, I14852 from Erfurt, provided a comparison. The search retained both windows for review.

## What the earlier miss tells us

The [regional search](../04_erfurt_connections/outputs/backward.tsv) checked both proposed locations against its genome-wide calls. It recovered neither, and its sequencing follow-up concerned other people. The [2,042-person survey](../../diaspora_survey/README.md) also scored this pair outside both selection thresholds. Those results leave a narrower question open. If one chromosomal copy really was shared across the proposed span, how often would the regional scan have detected it?

We inserted one shared copy at the positions the scan could measure in both women, kept the surrounding observations fixed and repeated the original search. Recovery required a call at least 8 cM long overlapping at least half of the inserted span. The [simulations](outputs/recovery.tsv) used 8,192 trials per condition.

| Inserted span on chromosome 3 | Markers in the main scan | Recovered with a shared copy | Called under simulated background |
|---|---:|---:|---:|
| **61–69 cM, common to both proposals** | **173** | **1,949 (23.8%)** | **2 (0.024%)** |
| 57–69 cM, first proposal | 263 | 3,979 (48.6%) | 2 (0.024%) |
| 61–73 cM, second proposal | 246 | 3,930 (48.0%) | 3 (0.037%) |

A true 8 cM segment sits exactly at the scan's minimum length. Losing part of either end can cost the entire call. Restricting the scan to transversions, which are less sensitive to common ancient DNA damage, left 76 markers in the intersection. That scan recovered zero of 8,192 inserted copies there. With all marker types and a Levantine reference alone, the scan recovered 78 of 8,192. These estimates describe the model at this pair's observed sites and flanks. They cannot tell us the probability that the women were related.

Knowing where to look changes the result. When we scored the 8 cM interval directly, only 33 of 8,192 simulated background scores reached the observed value. This comparison reuses evidence that selected the interval. The [marker accounting](outputs/contributions.tsv) shows that 84 of 173 sites contributed to the original historical score and supplied 2.29 of the later 3.64 log likelihood units. Another 78 sites lay on at least one modern array. The sites outside the original historical score contributed +1.35 units overall and −0.61 units when we repeated the scan on transversions alone. The simulations omit the original search across thousands of starting observations, so the count of 33 carries no significance level for discovery.

## What the extra sites add

The expanded public panel contained [148 additional transversions](outputs/coverage.tsv) called in both women in the intersection. After the original reference and spacing requirements, 31 remained with the mixed reference and 15 with the Levantine reference. These positions were absent from both earlier chromosome 3 screens. They come from the same samples and entered the wider survey, so they offer a check at different markers with limited independence.

The fixed interval scored slightly in favor of one shared copy with the mixed reference and slightly against it with the Levantine reference. Under the mixed reference, 1,601 of 8,192 simulated background scores (19.5%) equaled or exceeded the observation. Two of 13 [other 8 cM windows](outputs/background.tsv) for these women scored at least as high per marker. The extra sites met none of the three [registered criteria](DESIGN.md). Even with a full shared copy, only **34.1%** of simulations exceeded the mixed-reference background threshold. With the extra markers from the two 12 cM proposals, sensitivity for this threshold rose to 42.7% and 40.0% respectively. Both observed scores remained below it.

## Historical implications

The strongest reason to keep Qornet ed-Deir in view comes from the people buried there. The woman who ranked first for Venosa and İznik had a relative, QED-2, who ranked first for the Dobrić burial on the Adriatic. A single Roman-period family therefore recurs in searches from three shores. The Erfurt proposal gives us a specific stretch of chromosome 3 on which to ask whether some of that shared background also reached a medieval Jewish community.

The earlier [genome-wide comparison with ROQ3 at Tàrrega](../../medieval_jewish_kinship/outputs/stage2_jewish_vs_historical_hits.tsv) involved another person. A [15 cM proposal on chromosome 19](../04_erfurt_connections/outputs/intervals.tsv) concerned I14740 at Erfurt and failed both alternative checks. Neither replicates this chromosome 3 observation. The evidence still permits ordinary Mediterranean population sharing and chance selection. A genealogical link to Erfurt, a route between the burials and the religious affiliation of the Lebanese family remain unresolved.

The [reproduction guide](REPRODUCTION.md) gives the public inputs, measurement rules and verification procedure.
