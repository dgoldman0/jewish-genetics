# Pre-Registered Design: Genome-Wide Afro-Mediterranean Founder Haplotypes and `chr3p21.31` Recombination-Desert Persistence in Jewish Populations (`09_afro_mediterranean_haplotypes`)

**Date:** 2026-12-23  
**Repository:** `jewish-genetics` (`medieval_jewish_diaspora/09_afro_mediterranean_haplotypes/`)  
**Status:** Design specification (updated for array-ascertainment-immune homozygous-anchor IBS0 in Experiment B)

## 1. Scientific Motivation and Questions

Ashkenazi and Mediterranean Jewish genomes preserve minor North African and Afro-Mediterranean ancestry predating the medieval Ashkenazi founder bottleneck. High-frequency Ashkenazi founder segments appear readily in standard multi-centimorgan IBD scans; older Afro-Mediterranean haplotypes surviving at low frequency inside low-recombination genomic pockets can remain physically long (`3–9 Mb`) yet genetically short (`< 2.5 cM`), falling below standard `>= 4–8 cM` IBD thresholds.

Using public datasets exclusively, this study conducts an unbiased genome-wide screen followed by deep locus-level dissection of the `chr3p21.31` (`GRCh37 chr3:44.0–53.0 Mb`) recombination desert:

1. **Experiment A — Hypothesis-Free Genome-Wide Screen (22 Autosomes):** Identify all autosomal SNPs on the `232,939`-SNP public `GH_272` / `AADR v66.p1` overlap where an allele reaches high frequency in Sub-Saharan Africans (`p_SSA >= 0.15`) and low frequency in European non-Jewish references (`p_EUR <= 0.01`, ratio `>= 20×`, excluding `chr6` `MHC` and `chr8p23.1`). Compare individual-level Afro-Mediterranean allele burden between `272` public Ashkenazi Jewish genomes (`GH_272`) and `100` matched `1000 Genomes` European controls (`CEU` + `TSI`), and blindly rank non-overlapping `4-Mb` autosomal pockets by Ashkenazi multi-SNP carrier enrichment (`all SNPs` and `transversions-only`).
2. **Experiment B — Array-Complete Public Diaspora Carrier Bounds at `chr3p21.31` (`44–53 Mb`):** Commercial SNP arrays under-ascertain ultra-rare (`p_WE <= 0.02`) variants inside `chr3p21.31`. Because public Sardinian whole-genome anchor `HGDP00672.DG` is homozygous across the entire `46–52 Mb` Afro-Mediterranean core haplotype, opposing-homozygote (`IBS0`) screening against `HGDP00672.DG` across all array-typed homozygous sites provides an ascertainment-immune carrier screen across `GH_272` (`272` Ashkenazi, `221` homozygous sites in `46–52 Mb`), `Bray` (`467` Ashkenazi, `83` sites), `1000G CEU/TSI` (`100` controls), and `Behar/khazar3` (`1,774` modern Jewish diaspora and global comparators, `120` sites, containing `HGDP00672` itself as an internal `0`-`IBS0` positive control). Evaluate full core (`46–52 Mb`), inner core (`47–49.3 Mb`), and right flank (`49–52 Mb`) bounds alongside array-typed `p_SSA >= 0.10, p_WE <= 0.05` allele clustering across `44–53 Mb` in `GH_272` versus `1000G CEU/TSI`.
3. **Experiment C — Archaic & Spatial Polarity (`chr3:44–53 Mb`):** Partition `chr3:44–53 Mb` in `1-Mb` tiles across public archaic and early modern genomes (`Chimp`, `Altai Neanderthal`, `Vindija Neanderthal`, `Denisova`, `Tianyuan`, `Ust-Ishim`, `Taforalt`), `4000 BCE` Late Neolithic Tunisia (`I22852.AG`), homozygous Sardinian (`HGDP00672.DG`, including per-tile heterozygosity to verify ROH span), BedouinA (`HGDP00635.DG`), West African full-block anchor `NA19185.DG`, and `1348 CE` Tàrrega `ROQ13` to distinguish ancestral archaic-shared flanks from derived African core tiles.
4. **Experiment D — Global Ancient, 19-Panel Portable Network, and Phased Medieval Jewish Census:** Screen all `6,088` historical people in the `19`-panel `genetic-networks` release (`ef9e070`), all `23,098` `AADR v66.p1` ancient and modern individuals, all `243` `Carrión et al. Cell 2026` Roman/Visigothic Iberian burials, and all `35` phased diploid `GLIMPSE2` medieval Jewish genomes (`Erfurt`, `Tàrrega`, and `1190 CE Norwich`) on public `chr3p21.31` clade markers (`HGDP00672.DG` `sard_core_mask` and `HGDP00672.DG | NA19185.DG` `clade_mask`), with per-`1-Mb` phased comparisons between `1348 CE` Tàrrega `ROQ13` and public Sardinian, Late Neolithic Tunisian, Bedouin, Druze, and modern Ashkenazi cohorts.

## 2. Public Data Sources

- **Modern Ashkenazi and diaspora cohorts:**
  - `GH_272`: `272` unrelated Ashkenazi Jewish genotypes from Gladstein & Hammer (`232,939` autosomal SNPs matched to `AADR v66.p1`).
  - `Bray 467`: `467` Ashkenazi Jewish genotypes from Bray et al. (`GSE23636`, `95,988` autosomal SNPs matched to `AADR v66.p1`).
  - `Behar / khazar3`: `1,774` modern Jewish diaspora and global comparators (`Behar et al. 2010/2013`, `270,898` autosomal SNPs; `243` unambiguous aligned SNPs in `chr3:44–53 Mb`).
  - `1000 Genomes CEU/TSI`: `100` European diploid controls (`1,145,078` SNPs matched to `AADR v66.p1`).
- **Ancient & global reference archives:**
  - `AADR v66.p1` (`2M` compatibility panel, `23,098` individuals × `1,243,531` SNPs, `GRCh37`).
  - `Carrión et al. Cell 2026` (`243` Roman/Late Antique/Visigothic Iberian burials, `GRCh37`).
  - Phased diploid `GLIMPSE2` `chr3` BCFs for `32` Erfurt (`Waldman et al. 2022`) + Tàrrega (`Pallarés-Viña et al. 2026`, `PRJEB107193`) and `3` `1190 CE` Norwich (`Barnes et al. 2022`, `PRJEB55223`) medieval Jewish burials.
  - `genetic-networks` `19`-panel portable release (`ef9e070`, `cd1cc150...`, `6,088` historical people, `4,700` measured segments).

## 3. Validation Gates

1. **Gate 1a (Allele Polarity Concordance):** Pearson `r > 0.975` and `max_abs_diff < 0.25` between aligned `Behar/khazar3` PLINK allele frequencies and `GH_272` across `chr3:44–53 Mb` (checking for zero strand flips).
2. **Gate 1b (HGDP Mediterranean/Levantine Anchor Recovery):** Recovery of all four high-coverage public `HGDP` Mediterranean/Levantine carriers (`HGDP00672.DG` homozygous `>= 0.95` on `sard_core_mask`; `HGDP00635.DG`, `HGDP00568.DG`, and `HGDP00561.DG` carrying `>= 50%` of `sard_core_mask` with `Z >= 15`).
3. **Gate 1c (Array IBS0 Self-Control):** `HGDP00672` self-recovers inside `Behar/khazar3` with `0` opposing homozygotes across `>= 100` typed `46–52 Mb` sites.
4. **Gate 2 (Genome-Wide Enrichment Control):** `GH_272` carries significantly higher genome-wide `AFR`-enriched, European-rare allele burden than `1000G CEU/TSI` controls on both all SNPs and transversions-only (one-sided Mann–Whitney `p < 1e-6`).
5. **Gate 3 (Transversion Replication & Dual-Trial Determinism):** Ancient carriers promoted for interpretation replicate on transversions-only and pass coverage (`>= 40` called diagnostic SNPs across `44–53 Mb` or `>= 25` in the `46–52 Mb` core) and `AADR` `Pass` assessment checks. Two independent runs (`trial_a`, `trial_b`) yield byte-identical output TSVs, and offline `verify.py` audits zero private identifiers or host-specific paths in tracked files.

## 4. Interpretation Boundaries

- Enrichment of `AFR`-enriched, European-rare haplotypes in Ashkenazi and Mediterranean Jews aligns with historical African-to-Mediterranean gene flow predating the medieval Ashkenazi bottleneck; low recombination inside `3p21.31` preserves physical haplotype length over millennia and leaves the exact century of original African-to-Mediterranean transfer underdetermined by physical length alone.
- Zero opposing homozygotes against a homozygous anchor across array sites indicates compatibility with sharing a copy of the core haplotype; phased whole-genome sequencing of carriers is required to exclude sub-megabase recombination outside array-typed markers.
- Absence of intact carriers in a regional modern or ancient cohort places a binomial upper frequency bound governed by sample size and coverage; low-frequency presence below that bound remains open.
