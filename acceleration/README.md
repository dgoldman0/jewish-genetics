# Computing costs and reproducibility

These experiments test which calculations can be reused or accelerated without changing the results of the [historical replay](../historical_network/06_replay/README.md). Each comparison specifies the samples, their order and the measurements used to check agreement.

The [acceleration pilot](01_pilot/README.md) reproduced all 33 tables of the medieval replay with the Radeon GPU counting observed mismatches and the CPU calculating the weighted expectation. A separate test found that the way GLIMPSE2 groups input files can change genotype probabilities. Future comparisons should record the file list, its order and threads per region alongside the resulting calls.

The [reconstruction experiment](02_glimpse/README.md) kept the same four technical inputs in the same order. A mixed CPU and GPU calculation reproduced the intermediate probabilities and final records. This gives us a way to test a faster computation against a fixed batch before using it in a search. Comparing results across different batches still requires a separate check.

The [rephasing experiment](03_rephasing/README.md) preserved the installed program’s calls and genotype probabilities in two regions from one public sample. A revised CPU routine reduced rephasing time by 5.8% alongside mixed imputation. The scheduler can assign whole regions without regrouping the samples. Its effect on a live search remains unmeasured.

The [incremental search experiment](04_reuse/README.md) retained every window score so that a new connection could change which interval the search pursued. With the background and marker split fixed, adding 78 comparisons to 1,989 cached requests took 6.67 seconds against 114.28 seconds from scratch. The initial cache took 102.94 seconds to build. Both complete searches reproduced all 33 archived tables. A change to the underlying panel requires fresh calibration under this design.
