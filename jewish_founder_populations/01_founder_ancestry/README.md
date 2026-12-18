# Regional affinity on shared Ashkenazi segments

In 467 Ashkenazi participants from [Bray et al.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636), partners sharing long stretches of DNA tended to carry more of the alleles common in the Lebanese and Syrian comparison samples. The shift was **1.93% of the measured difference between the Levantine and Italian references** at those positions. It is an exploratory association. The number describes a difference in allele frequencies on both chromosome copies. It cannot be read as a percentage of ancestry.

![Regional affinity on matched stretches and correlations across chromosomes](figures/comparison.png)

## What the measurements support

Of 108,811 pairs, the search yielded 65,501 candidate segments at least 8 centimorgans (cM) long. Of these, 54,482 passed the check on separate markers. Resampling chromosomes gave a 95% interval of 1.40–2.47% of reference separation. None of 999 reassignments of the sharing profiles reached the observed value (one-sided p = 0.001 with the observed assignment included). The shift persisted using Spanish controls, transversions, 12 cM segments and the unfiltered calls. In the 4,615-pair continuity check, the observed 2,207 passing segments compared with 6–18 after independently shuffling identities every 2 cM.

The [registered array check](DESIGN.md) required a correlation above 0.90. Across 71,223 aligned markers the 18-person Ashkenazi panel gave **0.8981**. The diagnostic comparison with 27 people gave 0.9265. [Splits of the Bray sample](outputs/alignment.tsv) show that 18 people can yield correlations near the threshold even within one study. We retained the original failure. The search used 55,613 separate markers and the affinity estimate used the 40,121 check markers complete across Bray. Neighboring markers remain correlated. Allele frequencies used for detection, the probability of passing the check and the underlying ancestry can all covary. A useful further experiment would implant shared segments of known origin and compare detection rates by source.

## Do people who score higher also share more with the Erfurt core?

After accounting for eastern European affinity, the correlations of Levantine scores on odd and even chromosomes were 0.089 among 269 Gladstein–Hammer participants and −0.050 among 467 Bray participants. Neither passed the repeatability criterion. The corresponding correlations with excess sharing with the core over the eastern Erfurt group on the other chromosomes were 0.053 and 0.003 at 8 cM (one-sided p = 0.110 and 0.474). The [6 cM and western Tàrrega comparisons](outputs/between.tsv) also offer little predictive evidence. The weak reproducibility limits what this test can say about differences between people.

The local association has the direction reported by [Xue et al.](https://doi.org/10.1371/journal.pgen.1006644) using a different estimator. The comparison between people tests a separate implication and uses [archived medieval measurements](../../medieval_tsarfat/02_diaspora_ibd_and_european_source/README.md) with their original marker and assay limitations. The results leave several explanations open, including differential survival through a bottleneck and ancestry-dependent sensitivity.

## Reproduction

[Inputs and checksums](outputs/inputs.tsv) identify the public arrays, GRCh37 map and earlier estimates. Run `python3 scan.py` with the staged arrays, PLINK 1.9 and a C++17 compiler, then `python3 analyze.py` for the [estimates](outputs/local.tsv), [decisions](outputs/decisions.tsv) and figure. Run `python3 verify.py` to replay the two analyses from compact tables. The verifier checks continuity counts and alignment records. A full array rerun requires the staged inputs.
