# Tàrrega evidence under review

Use the [study review](../README.md) and [current status of each comparison](locus_review.tsv) for interpretation. The [original summary](loci_summary.tsv) preserves the decisions made by the program. The names `carrier`, `strict_rare_jew` and `Benchmark_RecentAJ` record selection rules and assigned roles. No row establishes a shared chromosome copy or an ancestry date.

## Review records

| File | Source and scope |
|---|---|
| [Original files](original_files.tsv) | Byte counts and SHA-256 digests of the design, four scripts and 14 tables as committed in `8b82c7fc4f4dcd9f03cf421007960eed346e8968`. Paths start at the study directory. The earlier interpretation and verification script remain in that commit. |
| [Locus review](locus_review.tsv) | One row per original comparison. Coordinates are inclusive GRCh37 base pairs from the run. The original verdict, current status and main reason for review are separate fields. The [design](../DESIGN.md) gives the intended windows. |
| [Chromosome 2 pilot](chr2_pilot_comparisons.tsv) | Transcription of the 22 December 2026 diagnostic output at its printed precision. The pilot used GRCh37 positions from 237,577,306 inclusive to 240,217,116 exclusive. Positive log likelihood ratios favor sharing among all four people. Each column identifies an alternative, including independent ROQ2 and full independence separately. |
| [Ancient screen flags](ancient_screen_flags.tsv) | The rows in the [saved top 20 per interval](aadr_mediterranean_top20_per_locus.tsv) meeting the original [screening rule](../audit_aadr_mediterranean.py#L357-L365). The count agrees with each of 40 [regional totals](aadr_mediterranean_region_summary.tsv), including zeros. Rank refers to the whole interval. On chromosome 7 the highest French score belongs to OBN004.AG, whose transversion score was −0.23. The French sample meeting all three thresholds was 2H07.SG, ranked eighth overall. |

The pilot output preceded the written design on 22 December 2026 (23:48 and 23:54 UTC respectively). The source inspected for the pilot was `forensic_chr2q37_detail.py` (22,774 bytes, SHA-256 `134fb841e40af46fb30dc86326ef4ca810e1dde075bb9babbc94a184ca35231e`). The original pilot script and log are outside this archive. The verifier checks the transcription against its recorded digest. It cannot reconstruct scores omitted from the later run.

## Limits of the original tables

* [Library calls](loci_library_replication.tsv) compare observed alleles to the two estimated modern copies. [Extended comparisons](loci_extended_carriers.tsv) use different site sets. For medieval samples they use imputed homozygotes with probability at least 0.99. The counts `core_conflicts` and `core_n` cover the specified interior. The selected spans can extend outside it and include a conflict.
* In [pairwise comparisons](loci_pairwise_edges.tsv), `diff_pct` gives a percentage for the chromosome 1 pairs. For comparisons with the Behar panel, the [writer](../audit_four_loci.py#L816-L822) stored a selected span in centimorgans in that column. The total marker count includes sites where a heterozygous genotype cannot contradict the target allele.
* The [genome-wide table](genomewide_phased_jewish_segments.tsv) lists intervals from a custom search. The [input manifest](inputs.tsv) records 16 public source files. It lacks separate digests for the imputed medieval genotype files and the derived Gladstein–Hammer panel used by the analysis. The study provides no comparison against a standard segment caller on the same inputs.

The default audit uses only the Python standard library. It checks the 19 preserved files against the manifest and checks the format of upstream metadata. Original genotype archives and imputation files are outside its scope. With NumPy available, `python3 -B tarrega_diaspora_haplotypes/verify.py --replay` also runs the two small synthetic examples from the study review against the preserved code. The examples test the behavior of that revision only.
