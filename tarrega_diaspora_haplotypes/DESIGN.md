# Pre-Registered Design: Multi-Locus Phased and Raw-Allele Audit of 1348 CE Tàrrega Diaspora Haplotypes

## 1. Objective

Test whether four surviving multi-way chromosomal overlaps linking 1348 CE Tàrrega burials (`PRJEB107193`), living Mediterranean Jewish references (`Behar et al. 2013`), and living Latin American genomes (`1000 Genomes Phase 3`) represent genuine single-copy pre-1348 Iberian Jewish haplotypes free of imputation donor leakage, unphased opposite-copy illusions, and common Western Mediterranean linkage-disequilibrium blocks.

Alongside the four focal loci, three companion audits bound the demographic and temporal interpretation:
1. **Genome-wide phased screening of focal Latin American carriers (`chr1–22`)** to distinguish contemporary (19th–20th century) Jewish admixture from sparse, older haplotype sharing.
2. **Replication screening in `GSE21248`** (`100` Latin American genomes: Colombia, Dominican Republic, Ecuador, Puerto Rico) against every verified phased haplotype.
3. **Ancient Mediterranean `AADR v66.p1 2M` screening** (Roman, Punic, Visigothic, Islamic, and Medieval Iberia, Italy, North Africa, Levant, and Aegean/Anatolia) to check whether verified Tàrrega haplotypes appear in pre-medieval Mediterranean populations.

## 2. Pre-Registered Candidate Loci

| Locus ID | Region (GRCh37) | Focal Latin American(s) | Focal 1348 Tàrrega Anchor(s) | Focal Modern Jewish Anchor(s) |
|---|---|---|---|---|
| `L1_chr2q37` | `chr2:237.58–240.22 Mb` (wide `236.92–241.83 Mb`) | `HG01191` (`PUR`) | `ROQ2` (`Tarrega_Iberian`), `ROQ4` (`Tarrega_West`); inspect `ROQ1` | `ItalyJew7`, `Morocco_Jew_14`, `Morocco_Jew_6` |
| `L2_chr1q31` | `chr1:185.95–205.88 Mb` (`ROQ2 × ROQ13` family block; sub-spans `187.75–194.22`, `192.52–198.75`, `183.80–201.08 Mb`) | `HG01174` (`PUR`), `HG01070` (`PUR`), `HG01311` (`PUR`) | `ROQ2`, `ROQ13`, `ROQ4` | Scan all `1,774` Behar/Tartu + `272` `GH_272` |
| `L3_chr3q11` | `chr3:93.91–104.87 Mb` (right of `87.9–93.9 Mb` pericentromeric mask) | `HG01979` (`PEL`) | `ROQ2` | `sephardic6tur` (`ROQ2 × sephardic6tur` `87.11–103.84 Mb`) |
| `L4_chr7q31` | `chr7:118.63–130.96 Mb` | `HG01136` (`CLM`) | `ROQ3` | `sephardic10tur` |

## 3. Competing Hypotheses

- **H0 (Methodological or background artifact):** Candidate overlaps dissolve once scored on phased `1000G` homologs and raw un-imputed Tàrrega reads, reflecting either (a) opposite-copy matching in the unphased modern/ancient genomes, (b) `GLIMPSE2` donor-panel copying from `1000G` into low-coverage ancient genomes, (c) recombination-map inflation or pericentromeric/subtelomeric low-diversity artifacts, or (d) common Western Mediterranean/Iberian haplotypes frequent in non-Jewish Spaniards (`IBS`), Italians (`TSI`), or non-Jewish Behar references.
- **H1 (Genuine pre-1348 Tàrrega haplotype surviving across multiple diaspora branches):** Raw un-imputed Tàrrega reads (all sites and transversions, replicated across separate WGS and capture libraries where available) match a *single* phased `1000G` homolog across `>= 4.0 cM` with zero-conflict concordance in living Mediterranean Jewish references and near-absence (`< 0.5%`) in non-Jewish European, Iberian, and global `1000G` / `Behar` cohorts.
- **H2 (Contemporary recent Jewish admixture vs. older small-fraction sharing in focal Latin Americans):** Under contemporary 19th–20th century Jewish ancestry (2–4 generations), a focal carrier will display multiple long (`>= 5 cM`) Jewish-specific tracts across many autosomes (comparable to recent-Ashkenazi benchmarks `GSM531197` and `HG00181`). Under an older colonial or pre-modern pulse, the focal carrier will exhibit only one or a few short tracts genome-wide.

## 4. Pre-Registered Pass/Fail Validation Gates

A candidate locus enters the verified catalog only if **all five** gates pass:

1. **Imputation-free raw-allele single-homolog support:** Raw un-imputed Tàrrega allele mismatch rate against one phased `1000G` homolog (`hap0` or `hap1`) falls below `0.65×` the chromosome baseline (`Z >= +3.0` all-site), with positive pure-raw IBD1 `LLR > 0` on **transversions alone** and consistent homolog direction across independent WGS and capture libraries when both exist.
2. **Symmetric single-copy likelihood preference:** One shared chromosome copy (`H_1copy`) outperforms opposite-copy inheritance in the ancient anchor (`H_opp_anc`), opposite-copy inheritance in the phased modern carrier (`H_opp_mod`), independent modern carrier (`H_sep_mod`), and full independence (`H_indep`), with LD-thinned (`>= 0.05 cM`) `LLR > +5.0` and positive transversion support.
3. **Continuous phased-homolog span & map audit:** Binned `500 kb` profiling checks unbroken single-homolog compatibility across `>= 4.0 cM` (cross-checked on `1000G` HapMap `b37` and independent `AADR`/reference genetic maps) with no phase-switch oscillation between `hap0` and `hap1`.
4. **Independent living Jewish concordance:** At least one living Jewish reference (`Behar/Tartu` or `GH_272`) matches the same phased homolog across the core with `<= 1` opposite homozygote (`0` interior to recombination breakpoints).
5. **Global and Iberian specificity:** Across all `5,008` phased `1000G` haplotypes (excluding the focal carrier's own copy) and `~1,500` non-Jewish Behar/Tartu samples, the exact phased haplotype occurs at `< 0.5%` in European/Iberian controls (`IBS`, `TSI`, `CEU`, `GBR`, `FIN`, `Spaniards`, `Basque`, `Sardinian`) and `< 0.5%` globally.

## 5. Identifiability Bounds

- Passing all five gates supports a shared single chromosome copy connecting a 1348 CE Tàrrega burial, living Jewish carrier(s), and a living Latin American carrier at that locus.
- Single-locus `4–10 cM` sharing cannot by itself assign a specific calendar century to the MRCA or distinguish forced conversion (*Converso* status) from alternative routes of pre- or post-1492 Iberian Jewish gene flow. Genome-wide carrier sharing and ancient Mediterranean `AADR` screening bound the recent (contemporary) and deep-ancient extremes without overclaiming exact migration dates.
- All analyses use strictly public datasets recorded with byte sizes and SHA-256 checksums in `outputs/inputs.tsv`.
