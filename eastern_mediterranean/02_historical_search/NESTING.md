# What does the learned hierarchy contribute?

The [historical search](DESIGN.md) uses the fitted hierarchy in all three regional screens. The first late run has already reported 14 selected pairs and 13 with recurrent support. This comparison is a follow-up, specified before extracting the alternative decisions.

Keep every genotype, pair, eligibility decision, chromosome split and threshold fixed. Run the original adaptive screen at revision ffcf18b on the three archived panels. The hierarchy learns on one chromosome set, tests proposed splits on another and predicts differences on the third. Rotate the assignments three times. Compare three quantities for each eligible pair.

* **Flat** uses the method's single-group expectation, with individual adjustments. Treat this built-in threshold diagnostic as a comparison of initial selections only.
* **Nested** uses the original learned hierarchy and the original chromosome correction in the segment test.
* **Regional** uses the same hierarchy with the local correction to expected mismatch and the fixed chromosome multiplier in the historical search.

Record the number of terminal groups, split decisions, agreement between chromosome sets and held-out root mean square errors on all markers and transversions. Smaller prediction errors support better background estimation under this loss. They do not measure sensitivity to relatives. Group assignments are statistical, independent of geography and historical labels.

Tabulate the union of initial selections, control recovery and changes by place, including the western comparison and Tell el-Hesi. Retain original segment decisions separately. For any extra initial selections from the flat or nested estimates, evaluate the fixed regional interval and marker stability checks directly, without counting the forced tests as regional discoveries. Replay any extra evaluations in reverse order. A recovered interval would merit review. The comparison shares data, and the methods condition on the same eligibility mask. Pairs excluded for lack of overlap or unstable background predictions remain unresolved.
