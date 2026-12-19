# How much does a longer match tell us?

The historical data give us a reason to keep examining shorter stretches. Among the medieval people we could compare with suitable peers, the rate of passing both marker checks on stretches from 8 to under 12 centimorgans (cM) was **42.7% for the original pairs and 6.1% after substitution**. These averages give each pair equal weight. Longer stretches repeated more often. The length bands leave the best cutoff unresolved.

For a modern participant, the question is harder. The original search reached a second historical person for 122 of 1,916 participants. Much of that reach was also possible with other people from the same medieval groups. The comparison gives us a way to tell how often the arrangement of the network alone can yield an apparent continuation.

## The modern test

We held the supported historical connections and their dates fixed. We then moved all the modern matches at one historical person together to another assignment within the same site, published population stratum and direct assay. This preserves where the modern intervals fall on the genome and how they cluster. A person could retain the original assignment in a draw. Of 1,566 starting entries, 1,497 could move. Two medieval people had no substitute, and the two later additions to the starting group had no modern entries.

The [original routes](../10_network_update/network/intervals.tsv) reproduced exactly. Each step needs physical overlap, a common stretch on the same chromosome, and an equal or earlier mean date. In the [9,999 reassignments](outputs/overlap.tsv) the main search reached 110.3 participants on average at the original 4 cM minimum. The middle 95% of counts ranged from 83 to 147. **2,253 of the 9,999 reassignments reached at least the observed 122** (upper-tail estimate 0.2254). Some people belong to the same families and the number of links varies by individual, so this comparison gives a conditional background for the search. It cannot identify which participants share an inherited chromosome copy.

| Minimum continuous overlap | Main network | Mean after reassignment | Exploratory network | Additional people observed | Mean additional people after reassignment |
|---|---:|---:|---:|---:|---:|
| 4 cM | 122 | 110.3 | 125 | 3 | 2.64 |
| 6 cM | 105 | 92.8 | 108 | 3 | 2.80 |
| 7 cM | 100 | 82.2 | 100 | 0 | 0.28 |
| 8 cM | 90 | 74.9 | 90 | 0 | 0.28 |
| 12 cM | 35 | 31.7 | 35 | 0 | 0.00 |

Both extra routes in the earlier exploratory study follow the same 6.74 cM stretch between Erfurt and Centocelle, Rome. About half the reassignments yielded at least three additional people at 4 cM. Those two routes remain worth investigating at the allele level. Their recurrence gives little evidence of improved individual placement across this sample.

There is a second source of sensitivity. The earlier medieval archive and the later cross-era surveys used different density and centromere rules. Applying the later filters to every long segment keeps [95 of 122 medieval links and 56 of 69 pairs](outputs/quality.tsv). The number of modern participants reached falls to 108, compared with 92.6 on average after reassignment. At 8 cM the same restriction gives 77 compared with 59.3 (upper-tail estimate 0.0329). This follow-up spans several thresholds and followed inspection of a control failure. A fresh test would be needed to use that difference to select an overlap rule.

## What repeats in a historical comparison?

A tract must show reduced mismatch in each of two disjoint sets of directly observed markers, including a separate check on transversions, which are less susceptible to common ancient DNA damage. We included calls regardless of the earlier pooled mismatch result. Both people needed the original coverage standard. The [catalogue](outputs/catalog.tsv) records the available length range, location and marker density for every call considered.

For each testable interval, we kept its coordinates and replaced one medieval person with an eligible peer at the same site, in the same population stratum and with the same direct assay. We averaged the measurable alternatives for that interval, then intervals for each original pair, then pairs. A pair can contribute to several length bands. The [full results](outputs/recovery.tsv) record where alternatives or sufficient observations were unavailable.

| Series and tract length | Compared intervals | Pairs | Original pair passed both | Reassigned pair passed both |
|---|---:|---:|---:|---:|
| Medieval, 8 to under 12 cM | 239 | 137 | 42.7% | 6.1% |
| Medieval, 12 to under 20 cM | 113 | 66 | 68.8% | 5.3% |
| Medieval, 20 cM and longer | 89 | 18 | 68.3% | 5.0% |
| Cross-era, 6 to under 8 cM | 8 | 8 | 25.0% | 15.0% |
| Cross-era, 8 to under 12 cM | 2 | 2 | 50.0% | 0.0% |

Restricting replacements to people within ten percentage points of the original coverage fraction gave similar medieval results. [Omitting both known medieval controls](outputs/without_controls.tsv) left 42.6% against 6.0% in the shortest medieval band. The medieval archive starts at 8 cM. The shorter range comes entirely from the later surveys, where ten cross-era intervals in all had measurable substitutes. The two longer cross-era comparisons involve the same individual from Blatné and the Erfurt father and daughter. Their outcomes are related. We have little basis to generalize from the medieval pattern to this setting.

## Why the parent and child exposed a weakness

The [positive controls](outputs/positive.tsv) recovered 15 of 28 eligible intervals between Tàrrega and Erfurt and 18 of 27 on Hvar. In the known Erfurt parent–child pair, **zero of 29** eligible intervals passed twice. Their one double pass in the original archive had roughly 154 markers per cM, below the subsequent minimum of 220.

For these relatives, the archived long calls outside the two hard exclusions total 3,103 cM. The remaining genome is already unusually similar. In the first partition the median mismatch was 18.25% inside the high-density segments and 17.91% outside. In the Tàrrega–Erfurt pair, the corresponding values were 18.08% and 23.94%. The same level of local similarity produces very different decisions depending on whose remaining genome defines the comparison.

In a [follow-up](DIAGNOSTIC.md) we changed only the comparison for the clean long intervals. Against peers at the same coordinates, 21 of the 29 Erfurt intervals cleared the two ratio thresholds on both partitions. Among 23 long Tàrrega–Erfurt intervals the figure was 12. Hvar had no eligible medieval replacement. The [comparison](outputs/background.tsv) suggests a specific problem with the reference for close family. These relatives were known before the follow-up, and different people can supply different observed positions. The proposed comparison needs additional controls before use in admission decisions.

## Can we predict the second check?

For each of [406 measurable intervals](outputs/predictions.tsv) outside the three positive controls, we excluded all training pairs containing either person under test. We predicted whether the second check would pass. Each pair had equal total weight. The [Brier score](outputs/errors.tsv) averages squared probability errors, so lower values indicate better predictions.

| Model | Medieval, 155 pairs | Cross-era, 11 pairs |
|---|---:|---:|
| Training pass rate | 0.201 | 0.278 |
| Continuous log length | 0.197 | 0.266 |
| Length, coverage, density, date gap, population, assay and background mismatch | 0.206 | 0.261 |
| Same features plus the first marker check | 0.212 | 0.250 |

Length alone improved the medieval score slightly. The richer model helped in the much smaller cross-era series and performed worse among the medieval pairs. Among the six cross-era first passes even the training pass rate did better. The [probability groups](outputs/calibration.tsv) show how far the forecasts depart from the observed fractions. Neither richer model met the planned test in both series.

The two sets of markers are disjoint. Imputation could use both, and nearby markers are correlated. Some substitutes may genuinely share the same stretch. These tests estimate reproducibility and how often a comparison can be achieved with someone else at the same positions. They cannot give the probability of descent or a calibrated rate of false family links. Both network releases and their admission rules remain unchanged.

## How much of the search ran automatically?

The [measurement runs](measurement/runs.tsv) used separate registers and the original 26-person public panel. The search chose distinct pairs, grouped the required samples, started the measurement program, checked its results and chose the next batch. It received no earlier verdicts. Starting at Tàrrega with ROQ4, we stopped the first invocation after 12 pairs and resumed from that state. The search reached 17 historical people in 24 batches covering 142 pairs.

In a separate search from all 26 people, [21 batches](measurement/batches.tsv) covered all 325 pairs. The newly calculated marker counts agreed with the archived measurements on all 320 eligible segments. The two searches took [about seven seconds together](measurement/elapsed.tsv) after preparation. This measures the work of selecting pairs and testing existing imputed coordinates against cached direct observations. New sequence acquisition, imputation and finding the coordinates remain separate work.

The general tool at [revision e0023a3](measurement/inputs.tsv) also reproduced every matched overlap result independently for the [main](measurement/main.tsv) and [exploratory](measurement/exploratory.tsv) panels. Its calibration command reads the current evidence and the comparison groups without issuing new requests. It leaves the choice of evidence rule open.

## Reproduction

The [design](DESIGN.md) records the known results and fixes the primary comparison. The [input manifest](outputs/inputs.tsv) identifies the public sources. The [historical register](outputs/people.tsv) retains the assay aliases, dates, damage and contamination review. The original 320 segments and 648 later unmasked segments reproduced all 15,488 stored count fields. The new [observations](outputs/observations.tsv) cover 494 selected originals and 3,223 substitutions. The GEEKOM used one low-priority worker for 25.78 seconds with 1.73 GiB peak memory and no new sequence downloads.

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` here with NumPy and the public repository history. This rebuilds the tables and reassignment results from the compact counts. A host with the original public archive and Git history can also use `verify.py --matrix PATH`. For split-host reproduction run `inputs.py` locally and stage `inputs.py`, `counts.py`, `extract.py`, `worker.py`, `outputs/{catalog,people,inputs}.tsv`, `work/{later_counts,pair_table}.tsv` and `work/original/` on GEEKOM. Run `OPENBLAS_NUM_THREADS=1 nice -n 15 python3 -B extract.py PATH` there with NumPy 2.5.5, where PATH names the public historical matrix. Keep genotypes in `work/worker/` on the compute host. Return only the two count and control tables and [cache manifest](outputs/worker_manifest.tsv). Run `historical.py`, `diagnostic.py`, `overlap.py` and the verifier locally.

The [measurement worker](worker.py) is restricted to the archived 26-person public test panel. It accepts the verified cache directory and one batch directory from Genetic Network Discovery, reads only the selected comparisons for scoring and writes the raw counts with the original coordinates. It requires a complete inventory before returning an empty survey. The caller owns selection and the decision rules. With the discovery repository alongside this study, run `python3 -B verify.py --tool ../../../genetic-network-discovery` to compare the fresh measurements with every saved medieval count.
