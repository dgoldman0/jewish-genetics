# Can recent sharing distinguish eastern European contact?

Among 342 pairs formed between 18 Ashkenazi participants and 19 Lithuanian or Belarusian participants, **two pairs shared a qualifying segment**. Both involved western Ashkenazi participants. This small sample offers little evidence that recent sharing in eastern Europe follows the pattern visible at medieval Erfurt.

![Observed regional sharing and simulated ability to detect added matches](figures/comparison.png)

## Concentration of the matches

One western participant matched a Belarusian participant over 11.49 centimorgans (cM) and another matched a Lithuanian participant over 8.17 cM. Both also matched the same French participant, who accounted for all three French matches in 486 pairs. None of 774 Italian pairs qualified. The alternative frequency model retained one of the two eastern European matches. Each fell below 12 cM. By comparison, the [within-Ashkenazi control](outputs/within.tsv) yielded 99 segments among 153 pairs at 8 cM.

We subtracted the mean of the French and two Italian comparison rates from each participant's eastern European rate. At 8 cM the eastern minus western difference was −0.096 cM per pair. All 48,620 assignments were at least as large in the predicted positive direction, including ties. These data provide little basis for geographical attribution to an individual eastern European population.

The [correlation](outputs/tests.tsv) of regional sharing on one chromosome set with excess sharing with the eastern Erfurt group on the other averaged −0.024 (one-sided p = 0.429). The two halves gave opposite directions. At 12 cM one half had no variation. Removing relatives and mixed assays changed the estimate at 8 cM to 0.141 (p = 0.179). The aggregate medieval matches showed an [advantage on observed transversions](outputs/agreement.tsv) of 7.47 percentage points for the eastern group and 7.28 for the core. The scarcity of geographic matches in the modern data limits this test.

## What size of difference could we detect?

Each [experiment](outputs/recovery.tsv) used 1,000 simulated samples with the observed background profiles randomly reassigned. Adding an average of one detectable 10 cM segment per eastern participant across the 19 comparison people amounts to 0.526 cM per pair. The geographic test detected that increase in 81.6% of trials, close to the 80% criterion. At half that rate it detected 37.6%. At zero there were no detections. Monte Carlo uncertainty at the one-segment rate is about 1.2 percentage points as a standard error, conditional on the chosen random allocations.

These results weigh against a large, concentrated excess of detectable matches in this sample. They leave smaller, older or more broadly shared contributions open. Power for predicting medieval sharing remains unestablished. The experiment assumes the additional segments have already passed detection. It gives no conversion from an amount of contact to the number of surviving matches.

The [length example](outputs/equivalence.tsv) takes a common ancestor 20 generations from each sampled lineage. Under a Poisson crossover model the chance of no breakpoint over a specified 8 cM span in 40 transmissions is exp(−40 × 0.08), or 4.08%. Moving contact from before to after settlement or reversing its direction leaves this probability unchanged when the total number of transmissions stays fixed. These times illustrate the ambiguity. They are hypothetical.

## Reproduction

See the [design](DESIGN.md), [tests](TEST.md), [public inputs](outputs/inputs.tsv) and earlier [medieval sample checks](../02_medieval_networks/outputs/roster.tsv). Run `python3 scan.py` with the staged public arrays after the medieval measurements, then `python3 analyze.py` for all tables and the figure. Run `python3 verify.py` to replay the geographic and medieval comparisons, [omissions](outputs/omissions.tsv), calibration and length examples.
