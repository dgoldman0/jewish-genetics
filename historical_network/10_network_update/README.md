# Which historical comparisons can extend the network?

One of the [six new cross-era candidates](outputs/six.tsv) passed both tests on separate groups of markers. That stretch connects the individual buried at Blatné in present-day Slovakia (I12991, 709–880 CE) to the daughter buried at Erfurt (I13869, 1276–1377 CE). It measures 8.92 centimorgans (cM), so it enters only the exploratory comparison. The main network requires 12 cM. The new surveys supplied no cross-era link of that length that cleared the quality checks.

## What a modern search can now reach

The updated network contains 139 qualifying historical segments across 70 pairs. Seventeen of those segments join the same two people on Hvar, Croatia. Neither person has a measured connection to the medieval starting group under the main rule. Repeating the search for all 1,916 public participants therefore gives the same 122 people whose starting intervals continue through a historical match.

The [comparison across releases](network/comparison.tsv) keeps all 1,566 starting entries fixed. Of 1,916 people on the Behar and Bray arrays, 619 have at least one entry. A modern route requires a common physical interval and at least 4 cM on the same chromosome at each step. Each new historical person must have an equal or earlier mean date. The [search from each burial](network/reach.tsv) can follow different stretches of DNA at successive steps.

| Historical evidence | People reached from the 28 starting burials | Modern participants with an extension | Modern pairs | Extended intervals |
|---|---:|---:|---:|---:|
| Original network | 28 | 122 | 103 | 110 |
| Updated main network | 28 | 122 | 103 | 110 |
| Shorter segments included through the earlier survey | 31 | 125 | 105 | 112 |
| Shorter segments included through both surveys | 32 | 125 | 105 | 112 |
| Diagnostic calculation before the two marker checks | 39 | 125 | 105 | 112 |

Both additional [modern intervals](network/intervals.tsv) come from the earlier survey. Two different pairs of Bray participants reach the same 6.74 cM stretch on chromosome 16 through the person buried at Erfurt recorded as I14741 and a person from Centocelle, Rome, recorded as R51 (1–400 CE). Three of these four participants gain their first extension. The fourth already had four others. R51 was a comparison individual. The two paths share a single historical observation, so their recurrence gives us one place to investigate how widely this stretch circulated.

The most informative limit comes from allowing all 38 additional segments that passed source, coverage and region checks, even the 16 that failed one or both marker tests. The search then reaches seven more historical people than the exploratory network and carries zero additional modern intervals to them. With these fixed starts, accepting weaker historical evidence has little scope to improve modern placement. Finding modern intervals that actually overlap the historical matches could change that result.

## What happened on chromosome 9

The [primary study](../../medieval_jewish_kinship/README.md) found overlapping matches with an Erfurt father and daughter. The split test asks how much of that signal remains on each of two smaller sets of directly observed markers. For the daughter, mismatch was 62% and 61% of the respective background rates, with 153 and 134 observations in the stretch. Both transversion checks also favored sharing. The measured interval runs from 82,120,667 to 89,172,482 bases on chromosome 9 of the GRCh37 assembly. The shorter consensus region used to investigate modern carriers has a different endpoint.

For the father, both mismatch rates favored sharing on the first set. On the second set the all-site mismatch rose to 104% of background and the transversion mismatch to 101%. That set includes 181 observations, of which 34 are transversions. The two records therefore give different admission decisions. The primary study's pooled and three-person observations remain useful. The network requires evidence for each individual comparison, and the father and daughter are related.

The [two chromosome 9 intervals](network/intersections.tsv) that reach the daughter in the modern search end at 13 and 29 cM. The Blatné stretch begins at 80.71 cM. These intervals give us no opportunity to follow that connection. The primary study instead started at the historical stretch and examined the reconstructed pattern between 82.12 and 88.70 million bases. Among [272 modern Ashkenazi controls](network/chr9_context.tsv) from the Gladstein–Hammer panel, two had fewer than 1% incompatible calls, with zero of 557 and two of 558. The next closest had 27 of 558. This comparison supplies a specific target for a search that starts at the historical interval. Treating these two matches as existing Behar or Bray starts would change the experiment.

| New comparison to Erfurt | Chromosome | Length in cM | First check | Second check | Disposition |
|---|---:|---:|---|---|---|
| Blatné I12991 with I14904 | 9 | 10.568 | Pass | Fail | Mixed evidence |
| Blatné I12991 with I13869 | 9 | 8.920 | Pass | Pass | Exploratory |
| Aghitu I1639 with I13869 | 15 | 6.667 | Fail | Fail | Failed |
| Hvar I33886 with I14737 | 22 | 6.369 | Sparse | Sparse | Low medieval coverage |
| Tarquinia TAQ004 with I13865 | 1 | 6.183 | Fail | Pass | Mixed evidence |
| Aghitu I1639 with I13861 | 17 | 6.151 | Sparse | Sparse | Low medieval coverage |

The two low-coverage medieval records had 61.27% and 58.99% of sites at genotype probability 0.99 or higher. The floor remains 65%. The tests on these rows are diagnostic. None of the [eleven nominated windows](outputs/focal.tsv) had an overlapping call of at least 6 cM. The newly supported interval came from the wider genome search.

## What the earlier surveys add

Once the [forecast evaluation](../06_replay/forecast_evaluation/README.md) was complete, we could release four people previously held aside. The Hvar pair (I33809 and I33893) served as a positive control. A further short stretch for this pair and three links between earlier comparison individuals and medieval people passed at the exploratory threshold. Those connect Centocelle to Erfurt, Rome to Tàrrega and Vranas to Erfurt. The [candidate ledger](outputs/candidates.tsv) distinguishes the two batches and the [survey ledger](outputs/review.tsv) separates pair outcomes from segment counts.

Across the two batches, 851 of 1,020 distinct comparisons had adequate coverage on both sides. For the other 169, coverage prevented a decision. The 1,020 include historical comparisons outside the original request list. A completed survey can resolve a question even when it adds no segment. Only the measurement of a particular pair can retire a nomination for it.

## Which comparisons are still open

The [nine measured nominations](network/retired.tsv) include both leads in the [single-participant example](network/example.tsv). The proposed Erfurt–Osijek stretch on chromosome 1 and Erfurt–Blatné stretch on chromosome 13 each lacked an overlapping tract of at least 6 cM. The Blatné individual did turn up elsewhere, on chromosome 9 with a different person at Erfurt. A nomination can identify a useful person to sequence even when it misses the particular connection. The example has five surviving starting entries and no further proposal in the present list.

Three of the nine nominations had been held aside. Closing the remaining six reduces the choices available from the 28 starting people from 296 to 290. The [six outstanding measurements](network/batch.tsv) concern other pairs. The [request register](network/handoff.tsv) preserves their identities across releases. These are the only outstanding measurements in the active register. The [six further choices](network/preview.tsv) show what the search would select if twelve slots were available.

## Evidence and reproduction

The [network record](network/inputs.tsv) fixes the two panels, programs and search results at Genetic Network Discovery revision `6eb5d8e`. From this directory, `python3 -B verify.py --tool ../../../genetic-network-discovery` checks that record against the committed discovery files. The tool's own verifier reruns the searches. The study verifier also works with the compact snapshot alone when the tool repository is absent.

The [design](DESIGN.md) fixes the evaluation. [Input identities](outputs/inputs.tsv) and the [assay register](outputs/people.tsv) preserve study accessions, quality flags, dates and direct-call aliases. The preparation step reconciled all 720 archived rows. It removed one repeated 4b observation, 16 short two-copy rows and 46 single-copy records from the duplicate Erfurt assay. This leaves [657 single-copy records](outputs/tracts.tsv). The newer source counts all rows in its pair totals, including four two-copy observations. The older source counts only those at least 6 cM long.

The [partition counts](outputs/counts.tsv) repeat the original marker assignment and use the same pair's remaining genome as the background, excluding all eligible tracts in that length regime. Nine intervals touched a hard exclusion. The other 648 have two rows each. Both partition decisions and all 5,120 count fields for the original 320 comparison segments reproduced [exactly](outputs/control.tsv). The largest difference between an admitted endpoint and interpolation on the direct-call map was 0.053 cM after rounding up. Placement uses the measured interval, with physical and genetic overlap both required.

The two partitions are disjoint. Ancient imputation and the pooled source checks could use observations from both. These tests measure consistency under a fixed rule. They cannot independently establish family degree or the ancestral route of any modern person.

Run `python3 -B verify.py` here to reconstruct the evidence from the pinned Git sources and saved counts. To regenerate the counts, run `python3 -B prepare.py` locally. Stage `common.py`, `measure.py`, `work/{roster,map,partition,check,audit}.tsv` and `outputs/{people,tracts}.tsv` under this study on GEEKOM. From there use the existing public matrix with `OPENBLAS_NUM_THREADS=1 nice -n 15 python3 -B measure.py ../../medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz` in an environment with NumPy. Copy back only `outputs/counts.tsv` and `outputs/control.tsv`, then run `python3 -B results.py` and `python3 -B verify.py`. A machine with both Git history and the archive can instead use `verify.py --matrix PATH`. The marker run took 23 seconds on one low-priority GEEKOM worker, with peak memory of 1.8 GiB. No new sequence downloads were needed.
