# Interpreting the cross-regional calls

The registered comparison found 13 primary pairs among 390. Three stretches persisted with both regional references. None recurred on transversions or at a western position. Two Hvar relatives, I33810.TW and I33886.TW, matched different Anatolian individuals on chromosome 18 in the mixed search alone. The two stretches intersect at 31–55.5 cM. The [earlier regional result](../02_historical_search/outputs/wide/pairs.tsv) for the Hvar relatives includes 37.72–86.34 cM on that chromosome. These observations prompted the following exploratory checks. They leave the original decision rules in place.

## Family comparison and fixed positions

Use all six pairings of those two people with İznik I8373.AG and Çapalıbağ I20571.AG. Measure the four searches and the fixed-window diagnostics of the [design](DESIGN.md) at 31–55.5 cM. Record the coincidence with the earlier Hvar result separately. If a shared copy connects the two branches at this position, the other pairings may help distinguish that possibility from two unrelated calls near a recurring location. Allele sampling and inheritance can hide some pairings. A common location in unphased data cannot identify which copy the people inherited.

For the three stretches that recurred with all three all-marker references, measure the same diagnostics inside their common interval. Also report the single additional pair with an overlap between both regional searches alone. These four windows were selected for their observed scores. The transversion analysis reuses some of those markers. Use counts, empty bins and raw log likelihood ratios to describe the loss of support.

## How often do similarly covered people match?

Choose a different comparison person for each of the 49 participants from the same historical panel. Require the same region and assay, at least the smallest reported marker count in the selected set, eligibility for the scan, and a family outside the 49. Use each comparison family at most once. Minimize the sum of absolute differences in reported 1240k marker counts globally by assigning people to families, taking the nearest eligible member of each family and breaking ties by identifier. Record coverage discrepancies and dates. These people can have western suggestions outside the 54 retained links.

Run the same four searches after replacing the Balkan person, the Anatolian person or both, preserving all 390 combinations in each set. Verify that all comparisons are eligible. Repeat in reverse order. Compare the number of pairs with a primary stretch, at least 8 cM shared with either regional reconstruction, with both, and with both plus transversions. Also count how often any primary stretch intersects the chromosome 18 window. Keep the original comparison separate.

Exchange selected and comparison status within each match in 8,192 replicates using NumPy PCG64 seed 39054. Move the two Hvar relatives together. Reuse each assignment across all pairs involving the same person. Report the central 95% of counts and the number reaching the observed count. This is a descriptive sensitivity check. Matching cannot ensure exchangeability by place, period, family structure, missingness or local ancestry. The comparisons are neither known negatives nor independent validation, and the chromosome 18 location was chosen after inspection.
