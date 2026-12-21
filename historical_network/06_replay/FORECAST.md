# Testing the cross-era predictions

The [completed evaluation](forecast_evaluation/README.md) scored 16 of 17 older genomes. At the registered eight-centimorgan threshold both shortlists contained the same single hit in 48 choices, compared with 19 in all 416 pairs. Neither forecast identified a qualifying interval. The primary study's separate marker-density and location checks left no eight-centimorgan segment to serve as a high-quality positive. The [original scores](forecast_evaluation/outputs/registered/rates.tsv) and the [additional quality check](forecast_evaluation/outputs/counts.tsv) are recorded separately.

The [fixed forecast](outputs/forecast_fixed.tsv) uses the search positions of the direct historical calls alone. The [updated forecast](outputs/forecast_updated.tsv) lets each medieval person use an interval supported in the first two available medieval checks, on the same stretch only. Both tables cover 17 older genomes by 26 distinct medieval people. Rank 1 has highest priority for an older person. The recorded window is in centimorgans on the archived map. The [plan](DESIGN.md) specifies how to judge these predictions.

On 19 December 2026 at 16:16:02 UTC the primary workstation had three of the 17 imputation checkpoints and no cross-era relationship tables. The roster comes from the previously selected primary study runs, so sample selection and earlier direct-call results were known. The two forecasts were computed before access to the new imputed outcomes. The final replay audit remained sealed until the forecasts were fixed. The two studies share underlying genetic observations. Agreement measures prediction across methods on these people.

Use the two forecast files as archived. The digest of [the direct list of hashes](outputs/screen_lock.tsv) is `7ded1fb59c005600570eaf1d7e173a8c48b68938d934d1f05e4ad8097cff1c20`. The digest of [the replay list](outputs/replay_lock.tsv), including the requests made in each round, is `da120c495df65612cefe4bf40b8bda70452afebd3ca0f09c59568f45e9f74b8b`. The evaluation preserved both files and their original hashes.

## Reproduce the comparison

The first evaluation used the following command in this directory with the primary study's quality, pair and verified segment tables.

```sh
python3 -B score_forecast.py ../../medieval_jewish_kinship/outputs
```

The [scorer](score_forecast.py) checks the two saved lists of hashes and requires all 17 quality records and the complete grid of 544 primary comparisons. It reconciles segment counts and quality flags before selecting the 26 distinct medieval records and the older people who pass the primary coverage threshold. The extra medieval library of I14852 and the five low-confidence medieval records remain outside the forecast. It reads the primary study's verified status for each segment. Coordinates in Morgans are multiplied by 100 before window comparison.

The default destination is a new directory at `work/forecast_evaluation`. Use `--out` to select another new directory. The scorer preserves the original forecasts, writes input hashes and produces pair details, counts by older genome and mean rates for the top three and all 26. The 8-centimorgan minimum is primary and 6 centimorgans is the sensitivity check. A hit requires a verified segment at the specified length. Overlap requires four centimorgans in the nominated window. The transversion check requires at least six observed transversions and a mismatch ratio below one. The joint measure requires overlap and transversion support on the same verified segment. Rates use all selected pairs as the denominator, with transversion measurability reported separately.

Before the primary release the scorer rejected the missing tables. Synthetic tests exercised complete and incomplete records, quality filtering, ties at the length and overlap boundaries, changes in top-three membership and missing transversion ratios. The completed run used the primary release at revision `85814c5`. Use `python3 -B forecast_evaluation/verify.py` to repeat the evaluation in a temporary directory and compare it with the archived results.
