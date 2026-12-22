# Crypto-Jewish / *Converso* (*Anusim*) Haplotype & IBD Discovery Study

This standalone public-data study applies our medieval-plus-modern multi-carrier diploid IBD framework to open-access Latin American, Iberian, Italian, and Early Modern colonial datasets that had not been systematically screened against our `31` imputed 14th-century medieval Jewish burials (`7` 1348 CE Tàrrega + `24` 1349 CE Erfurt; `26` independent family blocks) and `146` clean `Behar 2013` modern Jewish genomes.

All design gates and competing hypotheses are pre-registered in [`PLAN.md`](PLAN.md), every public input archive carries verified byte counts and SHA-256 checksums in [`outputs/inputs.tsv`](outputs/inputs.tsv), and the targeted manuscript is compiled at [`paper/converso_ibd_paper.pdf`](paper/converso_ibd_paper.pdf) ([`paper/converso_ibd_paper.tex`](paper/converso_ibd_paper.tex)).

---

## 1. Key Findings & Methodological Safeguards

1. **Forensic audit eliminates phasing-switch bias and `GLIMPSE2` leakage:**
   - Testing `18 / 18` top Latin American and Spanish `1000G × 1348 CE Tàrrega` tracts (`9–17 cM`) directly against raw, imputation-free `PRJEB107193` pseudo-haploid Tàrrega reads recovers IBD1 mismatch drops on both all SNPs and transversions (`ratio = 0.67–0.85`, $Z = +2.5$ to $+9.2$; e.g., Colombian `HG01351 × ROQ4` `17.41 cM`, `3,906` raw SNPs, `ratio = 0.724`, $Z = +9.23$, TV `0.735`), weighing against `GLIMPSE2` reference-donor leakage.
   - An initial phased single-homolog pilot uncovered a major `1000 Genomes Phase 3` trio/admixture phasing asymmetry suppressing un-trios (`TSI` `0 / 107`) relative to trio/admixed populations (`CLM`/`PUR`/`IBS`). All production analyses therefore use a **phase-free unphased diploid IBD engine** (`<= 1` opposite homozygote, explicit chromosome-arm splitting across GRCh37 centromeres/MHC/`chr8p23` and `> 1.0 cM` map gaps, conservative LD-thinned `>= 0.05 cM` diploid Cotterman IBD1 `LLR >= 10.0`, and family-block collapsing across `26` independent medieval families), treating all `13` `1000G` populations with identical mathematical symmetry.
   - Admixed African-Atlantic controls (`ACB` `96`, `het = 0.283`; `ASW` `61`, `het = 0.288`) match or exceed Latin American heterozygosity (`CLM` `0.282`, `MXL` `0.278`, `PEL` `0.254`) and score **`0 / 157`** on Module 2's Jewish-specific gate, weighing against admixed-heterozygosity inflation.

2. **Module 2 (`1000G` × `87` Raw `Behar 2013` Modern Jews, zero imputation, zero phasing bias; [`outputs/cohort_carrier_summary.tsv`](outputs/cohort_carrier_summary.tsv), [`outputs/statistical_tests_summary.tsv`](outputs/statistical_tests_summary.tsv)):**
   - Across **`347` Latin American WGS genomes**, **`30 / 347` (`8.6%`)** carry `>= 1` multi-carrier Jewish-specific haplotype (`>= 2` independent Jewish lineages across `26` medieval families + `87` Western Med/NAfr/Italian/Ashkenazi Jews, `<= 2 / 289` in `CEU+GBR+FIN`, `0 / 211` in `CHB+YRI`, and `>= 5×` Jewish enrichment over `526` European/Iberian/Basque comparators) versus **`0 / 657` (`0.0%`) across all seven negative-control groups** (`CEU` `0/99`, `GBR` `0/91`, `FIN` `0/99`, `ASW` `0/61`, `ACB` `0/96`, `CHB` `0/103`, `YRI` `0/108`; one-sided Fisher $p = 6.13 \times 10^{-15}$).
   - Restricting to **Sephardic/Maghrebi/Tàrrega-linked** Jewish-specific loci recovers **`23 / 347` (`6.6%`)** Latin Americans (`MXL` `6/64` [`9.4%`], `PUR` `8/104` [`7.7%`], `CLM` `7/94` [`7.4%`], `PEL` `2/85` [`2.4%`]) and **`3 / 107` (`2.8%`)** modern Spaniards (`IBS`, `5/107` [`4.7%`] all Jewish-specific, $p = 4.97 \times 10^{-5}$ vs. controls) against **`0 / 107` (`0.0%`)** Tuscan Italians (`TSI`, $p = 1.73 \times 10^{-3}$ vs. Latin America) and **`0 / 657` (`0.0%`)** controls ($p = 1.49 \times 10^{-11}$).
   - **Per-European-genome convergence:** Normalizing each population's Sephardic/Maghrebi-specific carrier rate by its `3`-way autosomal European ancestry fraction (`PEL` `22.6%` EUR, `MXL` `51.2%`, `CLM` `66.1%`, `PUR` `70.6%`, `IBS` `99.1%`) collapses Lima (`10.4%`), Puerto Rico (`10.9%`), and Medellín (`11.3%`) onto a consistent `~10–11%` per-European-genome density (`MXL` `18.3%`), roughly `4–6×` above modern Spain (`IBS` `2.8%`), consistent with preferential early colonial *Converso* migration and colonial founder amplification.

3. **Module 1 (`1000G` × `31` Imputed Medieval Jewish Burials on `1.1M` `1240k` SNPs) & Branch Polarity:**
   - Phase-free diploid sharing on the dense `1240k` grid displays a `2.4–4.5×` **1348 CE Tàrrega over 1349 CE Erfurt** excess across all five Iberian-ancestry cohorts (`CLM` `0.149` vs. `0.033 cM` [`4.5×`], `PEL` `0.044` vs. `0.010` [`4.4×`], `IBS` `0.078` vs. `0.018` [`4.3×`], `PUR` `0.115` vs. `0.047` [`2.4×`], `MXL` `0.080` vs. `0.034` [`2.4×`]) contrasted with `0.000 cM` Tàrrega in `TSI` (`0/107`) and `6 / 7` negative-control cohorts (`0 / 566`).
   - Across `1000G` Latin American Jewish-specific loci (`n = 32`), `24 / 32` (`75%`) carry Sephardic/Maghrebi/Tàrrega branches (`8` Sephardic/Maghrebi-only, `16` Pan-Jewish) and `8 / 32` are Ashkenazi/Erfurt-only; in `TSI` (`n = 2`), `2 / 2` are Ashkenazi/Erfurt-only.

4. **Module 4 (Independent Latin American Replication in `GSE21248`, `n = 100`; [`outputs/multi_locus_candidates_and_benchmarks.tsv`](outputs/multi_locus_candidates_and_benchmarks.tsv)):**
   - Matching `GSE21248` (`Bryc et al. 2010`, Illumina 610-Quad: `26` Colombian, `27` Dominican, `20` Ecuadorian, `27` Puerto Rican) by `rsID` onto `khazar3` (`270,711 / 270,898`) and calibrating `AA/AB/BB` polarity against `1000G CLM+PUR` yields `216,679` unambiguous SNPs (median `AF r = 0.9872`).
   - One New York biobank Puerto Rican donor (**`GSM531197`**) acts as an internal positive benchmark for **recent Ashkenazi admixture**: **`22` distinct Jewish-specific loci across `16` autosomes totaling `195.6 cM`** (`13 / 22` Ashkenazi/Erfurt-only, `0` Tàrrega vs. `2` Erfurt in the medieval scan), cleanly separated by an order of magnitude from colonial *Converso* profiles (`1–2` loci, `5–19 cM`).
   - Excluding `GSM531197`, **`11 / 99` (`11.1%`)** `GSE21248` Latin Americans carry Sephardic/Tàrrega-linked Jewish-specific haplotypes (`Puerto Rico` `3/26` [`11.5%`], `Colombia` `3/26` [`11.5%`], `Dominican Republic` `3/27` [`11.1%`], `Ecuador` `2/20` [`10.0%`]) versus **`5 / 500` (`1.0%`)** `1000G` controls scored on the identical `216,679`-SNP mask (Fisher $p = 3.23 \times 10^{-6}$; vs. `5 / 289` NEUR $p = 2.53 \times 10^{-4}$).
   - Combining Modules 1, 2, and 4 surfaces **`7` multi-locus (`>= 2` chromosomes, `12.0–19.3 cM`) colonial *Converso* candidates** across Puerto Rico (`GSM531190`, `GSM531200`, `HG01104`), Medellín (`HG01374`), Lima (`HG01979`), the Dominican Republic (`GSM531142`, carrying a `6`-lineage Jewish cluster on `chr3` with `0 / 526` non-Jewish Europeans), and Ecuador (`GSM531175`), alongside `61` poly-locus Latin American/Iberian tracts distributed across `16 / 22` autosomes ([`outputs/jewish_specific_loci_catalog.tsv`](outputs/jewish_specific_loci_catalog.tsv)).

5. **Module 3 (Post-1300 CE Early Modern & Colonial `AADR v66.p1 2M` Archaeological Audit, `n = 234`; [`outputs/aadr_post1300_group_summary.tsv`](outputs/aadr_post1300_group_summary.tsv), [`outputs/aadr_post1300_burials_key.tsv`](outputs/aadr_post1300_burials_key.tsv)):**
   - Screening `234` post-1300 CE burials (`>= 50k` SNPs)—including `22` Early Modern Portugal (`1300–1850 CE`), `11` Late Medieval/Morisco Spain, `23` Early Modern Lazio/Sardinia, `23` Ottoman Turkey/Serbia, `25` Colonial Americas (incl. `Mexico_Colonial_European`, `Peru_Colonial_Colonial`, `Argentina_Cordoba_700BP-oEurope`), `68` Early Modern Belgium, and `57` Early Modern England controls—yields **`0 / 234` burials** with a full-genome Jewish/Levantine `f4(YRI, Burial; Basque/Spanish.DG, Erfurt-ME)` transversion shift (`Z >= +3.0`; `Portugal_EarlyModern` mean `-0.00124` matches `England_EarlyModern_Ctrl` `-0.00123`). Early Modern archaeological burials without full Jewish ancestry therefore require dense diploid imputation to test `1%–5%` admixed *Converso* tracts.

![Converso Cohort Enrichment, Independent GSE21248 Replication, Medieval Polarity, and Ashkenazi Separation](figures/fig1_converso_cohort_enrichment_and_replication.png)

![Genome-Wide Poly-Locus Ideogram of Modern Converso Haplotypes and Early Modern Archaeological f4 Null](figures/fig2_converso_ideogram_and_aadr_earlymodern.png)

---

## 2. Reproducibility & Verification

Run the standalone verification suite locally (`< 2 s`):

```bash
python3 converso_ibd_discovery/verify.py
```
