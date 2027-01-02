# Tracing the Norwich segment on chromosome 4

The [comparison with Tàrrega](RESULTS.md) identifies which of the
medieval matches fits the stretch shared by Norwich and the man from
the Akbari cohort. The same person fits both of them across the overlap.
The search for earlier examples remains inconclusive.

## Evidence and interpretation

The [design](DESIGN.md) separates the original full interval from the
medieval overlap and shorter pieces. The reconstruction uses the
[previously selected profiles](../outputs/modern_candidates.tsv), so its
read and modern comparisons are conditional checks. The columns in the
[site table](outputs/reconstruction.tsv) give GRCh37 positions, the
medieval map in centimorgans, the two alleles and the proposed state.
A fixed allele comes from a homozygote that is compatible with the
other person. For two heterozygotes we require a unique allele specified
by at least one modern homozygote among at least two typed modern profiles.
These states do not establish physical phase.

The [search](survey.py) uses observed single-allele calls. Exclude
the focal and medieval participants and their connected groups. Keep
families together across five folds. For each target estimate the
frequency of the proposed allele in its panel or capture region from
the other folds, shrinking toward the pooled frequency with weight 50.
Limit frequencies to 0.03–0.97 for scoring. A carrier has a one-half
chance to supply the shared copy. For a match at frequency *p* the log
score is ln(0.5 + 0.5 / *p*). For a mismatch it is ln(0.5).
[Low-frequency observations](outputs/rare_matches.tsv) use the
unclipped frequencies. Linked markers make these scores descriptive.

Split each interval into ten equal physical blocks and nominate the top
25 profiles on even blocks numbered from zero. Require positive scores
on both splits and the withheld transversions. Compare the smaller of
the two split scores to the best such result for each of 52 other
imputed medieval chromosome copies, repeating the entire selection on
the same markers. Require the score to exceed both the interval and
survey-wide 95th percentiles, with and without modern assignments.
These copies can carry genuine sharing. They are an empirical comparison
set, with two copies per person.

The [simulation](outputs/simulation.tsv) counts positive scores before
selection under independent draws. The [injection check](power.py)
retains actual backgrounds and missing calls. It replaces half the
observations in expectation with the proposed allele, then applies
the original rank cutoffs and both score thresholds. The copies that
distinguish the Tàrrega comparisons, flanking limits, individual blocks
and injection check describe the findings after the original survey.
They leave its selection rules intact.

The [registered intervals](outputs/registry_intervals.tsv) use physical
overlap. The [Pattern Atlas search](outputs/atlas.tsv) applies separate
map coordinates to the same physical stretch. The catalog includes a
core with SB676, I14903, I14741 and ROQ2. Prior evidence contributed to
its fit. The catalog labels its damage review as unknown.

## Reproduction

Run `python3 -BS verify.py` from this directory. Export `AKBARI` to
check the [source intake](https://github.com/dgoldman0/adna-cross-site-kinship/tree/9e0a2e854baa138a42095259e7b50ec96aa81638/akbari_1240k)
and screen tables too. Run `python3 -B figure.py` with Matplotlib
to rebuild the figure.

For a complete replay, use the [parent study environment](../README.md#reproduction)
and its prepared panel and sequence reads. The [input hashes](outputs/inputs.tsv)
include the public registry, the two imputation files and supporting
study tables. The parent study records the modern panels and read sources.
Use the [catalog built from 73a09d0](https://github.com/dgoldman0/genetic-pattern-atlas/tree/73a09d0bffa34ed3deaa46ad2d2c9a07e12935d0)
with manifest `fd031e7bc1c416fba612071a060f975095002a2dfe4db0067aabb4101e44d60f`.
Set `ARCHIVE` to the directory containing `store`, `population.json` and
`seal.json`. Set `PATTERN_SOURCE` to the [catalog reader checkout](https://github.com/dgoldman0/genetic-pattern-atlas/tree/a4156ed01693d1a674d555a0cb7ea119ee9fd384).
With separate copies of the compact input tables, set `SCREEN_TABLES` to
the Akbari screen outputs and `MEDIEVAL_TABLES` to the medieval kinship
outputs. By default the script reads both directories from the source
checkouts. Run `bash reproduce.sh`. The final check compares all rebuilt tables
with the tracked hashes. The study exports no individual modern genotypes.
