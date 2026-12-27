# Evidence behind the medieval network

The [pair decisions](outputs/decisions.tsv) cover all 97 direct contacts among the 32 medieval starting people and the Hvar comparison. The [review plan](DESIGN.md) defines the claim for each comparison. Discovery derives the validation tier when it reads the portable collection.

| Support for using the pair | Medieval pairs | Hvar pairs | Evidence |
|---|---:|---:|---|
| Reproduced screen (V1) | 93 | 1 | At least one primary interval passed both reserved-marker tests. |
| Nominated (V0 only) | 3 | 0 | Two documented Erfurt family relationships and the Tàrrega ROQ12–ROQ2 read comparison. |
| Under review | 1 | 0 | ROQ7–I14736.AG has positive read evidence and a failed primary marker test. |

The [archived counts](outputs/reserved.tsv) reproduce the 197 admitted intervals from Studies 06, 10, 14 and 17. The later region and marker-density filters retain 152 intervals on 78 pairs. Each interval carries its own flag. Reusing the two marker partitions contributes no additional sensitivity tests. The [five read comparisons](outputs/reads.tsv) retain the two ROQ12 fits separately. The libraries may overlap, so the comparisons cannot establish independent replication.

The [search replay](search/README.md) measures the effect of those decisions. At V1, paths through one or two intermediaries reach 287 unlinked medieval pairs. For 92 of them the search now returns earlier results.

## Earlier tests and chromosome searches

The [window index](outputs/window_index.tsv) identifies 33 primary tests of 32 pairs without a direct comparison in the network. Four windows had too few markers to decide. The other 29 failed one or both tests. One chromosome 7 result already appears with the Erfurt recheck. Each result concerns only the original interval. In particular, the sparse chromosome 19 test of I14851.AG and ROQ7 says nothing about their possible overlap on chromosome 14.

Study 21 examined which copy of a chromosome people might share. The [51 primary cases](outputs/phase_review_primary.tsv) and [479 sensitivity runs](outputs/phase_review_sensitivity.tsv) retain the original groups, coordinates in centimorgans and warnings. Four of the five [validation checks](outputs/validation_gates.tsv) failed, including a [held-out marker test](outputs/holdout_allele_audit.tsv) in which the method made no predictions for the maternal control. These results describe the model's behavior. They provide no validation credit for a pair.

The [cross-panel results](outputs/cross_panel.tsv) retain 341 comparisons in Study 16 and 535 in Study 17. Both studies examined 304 of the same pairs. None of the 572 distinct pairs passed the joint screen. The [24 rejected windows](outputs/rejected.tsv) each describe a particular interval. One used I8369.TW, whereas the collection carries I8369.AG.TW. The [Eastern reviews](../norwich_release/outputs/family/reviews.tsv) keep 28 pending and three retired proposals. When the two exact assays are present and the graph has no comparison, the portable collection can report the test as a prior result.

The [Norwich entry table](outputs/entries.tsv) lists 352 three-person tests by modern seed and historical origin. Of 320 Bray matches, 175 had a positive all-marker contrast and 111 met the stronger criterion. None of the 32 Behar matches passed either standard. In the [four-person tests](outputs/quartets.tsv), both log likelihood contrasts were positive for 10 of 11 primary and 53 of 55 exploratory comparisons. The stronger flag held for eight and 51 respectively. These tests concern a modern match to a medieval pair. A failed entry test leaves the historical relationship unchanged.

The [regional table](outputs/regional.tsv) uses inclusive GRCh37 coordinates. The reference is the original TSV line number including the header, with multiple lines for repeated cluster nominations. The sources are Study 22's Levant screen and medieval extensions, Study 23's dense Sidon calls in the higher-coverage group, Study 24's Tell el-Hesi comparisons and the [unjoined chromosome 6 calls](../../jewish_levantine_sharing/chr6_nested/README.md). Tell el-Hesi rows describe tested windows. The [backward comparisons](outputs/backward.tsv) retain all 237 opportunities, including two additional paths that lacked adequate peers for calibration.

At chromosome 6, joining across a 0.31 cM gap makes the Tàrrega–Erfurt match look 13.34 cM long. The [unjoined intersection](outputs/chr6_intersections.tsv) at posterior 0.99 and a 3 cM minimum reaches 3.229 cM. The [257 determined bases](outputs/chr6_conditional.tsv) depend on the original shared-copy assumption. The overlaps leave the identity of that copy and the order of the two proposed connections open.

## Two extended Erfurt intervals

The public matrix reproduced all 5,120 counts and 640 decisions for the 320 [control calls](outputs/replay.tsv). Both earlier calls passed the first check and failed the audit. At the [new endpoints](outputs/erfurt.tsv) the registered profiles gave the same result. Rates below are inside divided by outside on the audit partition. The rule requires less than 0.90 overall and less than 1.00 on transversions.

| GRCh37 interval | Direct assays | All markers | Transversions | Check / audit |
|---|---|---:|---:|---|
| Chr 7, 137095766–150477464 | I13863.AG.TW and I14736.AG | 0.745 | 1.054 | pass / fail |
| Chr 1, 240850793–249210707 | I14847.SG and I14897.AG.TW | 0.937 | 1.042 | pass / fail |
| Same chr 1 interval | I14847.AG and I14897.AG.TW | 0.735 | 0.581 | pass / pass |

For grave 17 the capture and shotgun records share the library identifier S14847.Y1.E1.L1. The capture assay gives a reason to retain the chromosome 1 interval for follow-up. The added flank alone has too few transversions in both capture partitions. Neither interval qualifies for the primary network.

## The two AT-590B records

A tooth (IAG001.AG) and a petrous sample (I12978.AG) share a skeletal code and one laboratory date at Yagshiin-Khuduu. Their reported maternal lineages differ. On the [same 49,610 sites](outputs/identity.tsv) the two records disagree at 14.27%, close to the 14.36% and 14.05% comparisons with the other local burial, YAG001.AG. Restricting to 17,567 transversions gives 12.10%, 12.16% and 11.63%. In each of the three positive controls the assays of one person had fewer mismatches than either comparison on all 22 autosomes. The disputed pair did so on only five autosomes overall and three on transversions.

The profiles lack the expected reduction for duplicate samples. Keep both records separate. The shared metadata still need archival clarification. The [sample table](outputs/identity_samples.tsv) records tissue, date, assay, libraries and warnings, including those on YAG001.AG. The [earlier enrollment](../../medieval_jewish_diaspora/11_east_eurasian_affinities/README.md) retains its conservative exclusion.

## Reproduction

With the sibling Discovery checkout present, run `python3 -B network_registry/review/verify.py` from the repository root. It checks the worker counts and regenerates the review in a temporary directory. The [input manifest](outputs/inputs.tsv) gives public accessions, files and SHA-256 digests. To repeat the count extraction on a compute host with NumPy and zstd, run `recheck.py MATRIX ARCHIVE` with the public medieval matrix and the directory containing the four [AADR inputs](outputs/reference.tsv). Run `build.py` afterwards to regenerate compact review files. Selection and panel replays use the archived study tables. These checks do not repeat imputation or sequence alignment.
