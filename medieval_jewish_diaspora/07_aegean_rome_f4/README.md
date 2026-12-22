# Pre-Slavic Aegean and Anatolian References versus Imperial and Late Antique Rome (`07_aegean_rome_f4`)

## Summary

Across `1,145,078` unambiguous autosomal SNPs (`209,767` transversions) in `AADR v66.p1`, `1348 CE` Tàrrega (`PRJEB107193`), `14th`-century Erfurt, `1190 CE` Norwich, `272` public Gladstein–Hammer Ashkenazi genomes (`GH_272`), and `22` Behar/Tartu public reference populations, an apparent strong genome-wide preference for Imperial Rome (`0–400 CE` Lazio, `n = 44`) over pooled Imperial Roman Anatolia (`Z = +9.0` to `+10.4` under outgroup `Han`) traces almost entirely to **two East-Eurasian-shifted Pontic Black Sea burials at Cedit (Samsun, Turkey: `I4529.SG` and `I4531.AG`)**. Once those two burials are excluded, Imperial Roman Anatolia (`n = 10`), Central Anatolian Plateau burials (`Boğazköy`, `Gordion`, `n = 4`), Western Aegean/Marmara Roman–Byzantine Anatolia (`Muğla`, `Bursa`, `İznik`, `Zeytinliada`, `n = 37`), Classical Greek colonists (`n = 22`), Imperial Sicily (`n = 8`), Late Antique Basilicata (`n = 6`), and Imperial Rome (`n = 44`) form a broadly equivalent central-to-Aegean Mediterranean autosomal continuum (`|Z| <= 2.4` on transversions across medieval and living Western Jewish groups). The sole consistent regional separation separates **Southeast Anatolia / Upper Mesopotamia (`>= 37.0°E`: `Dara/Mardin`, `Oylum Höyük/Kilis`, `Tilbeşar/Gaziantep`, `NevalıÇori/Şanlıurfa`, `n = 15`)** from both Imperial Rome and Western Aegean/Marmara Anatolia (`Z_all = +3.7` to `+6.1`, `Z_tv = +1.9` to `+4.7` across Western/Mediterranean Jewish panels, vanishing in living Iraqi Jews at `Z_all = +0.28` / `+0.64`).

![Central versus Eastern Mediterranean f4 contrast and Anatolian outgroup diagnostic](figures/aegean_rome_f4.png)

## Key Findings

### 1. Leave-One-Out Leverage Isolates the Cedit (Samsun) Outgroup Trap

In the pre-registered pooled test `f4(Han, Target; Anatolia_ImperialRoman, Italy_Imperial_Rome)`, every medieval and modern Jewish panel favored `Italy_Imperial_Rome` at `Z_all = +8.20` to `+10.43` (`Z_tv = +4.11` to `+6.20`), extending equally to modern Sicilian (`+9.46`), Greek (`+8.73`), Iraqi Jewish (`+8.95`), Palestinian (`+12.41`), and Mozabite (`+11.78`) controls ([f4_core.tsv](outputs/f4_core.tsv), [f4_controls.tsv](outputs/f4_controls.tsv)).

Leave-one-individual-out jackknife testing ([f4_loo_leverage.tsv](outputs/f4_loo_leverage.tsv)) and per-individual outgroup-affinity profiling across all `57` Roman and Byzantine Anatolian burials ([f4_anatolia_individuals.tsv](outputs/f4_anatolia_individuals.tsv)) trace this pooled signal to two burials from Cedit (Samsun) on the northern Pontic coast:

- `I4529.SG` (`Cedit, Samsun`, `lon = 36.33°E`): `f4(Mbuti, Han; Italy_Imperial_Rome, I4529.SG) = +0.00182` (`Z = +9.84`, transversions `Z = +6.19`). Dropping `I4529.SG` alone drops `Erfurt_ME` pooled `Z_all` from `+9.70` to `+2.75` (`Z_tv: +6.20` to `+1.99`).
- `I4531.AG` (`Cedit, Samsun`, `lon = 36.33°E`): `f4(Mbuti, Han; Italy_Imperial_Rome, I4531.AG) = +0.00171` (`Z = +9.69`, transversions `Z = +4.80`).
- Excluding both Cedit burials (`Anatolia_ImperialRoman_noCedit`, `n = 10`) collapses `f4(Han, Target; Anatolia_ImperialRoman_noCedit, Italy_Imperial_Rome)` to statistical zero across every tested medieval and modern panel (`Erfurt_ME Z_all = -0.69`, `Z_tv = +0.35`; `Tarrega_West -0.46 / -0.89`; `GH_272 -1.05 / -0.31`; `Behar_ItalyJew -0.63 / +0.76`; pure shotgun `Anatolia_ImperialRoman_SG_noCedit` vs `Italy_Imperial_Rome_SG`: `Erfurt_ME -0.70 / -0.35`).

### 2. Geographic Structure: Central–Aegean Mediterranean Continuum versus Upper Mesopotamia

Partitioning Roman and Byzantine Anatolia by pre-registered longitude (`< 30.5°E` Western Aegean/Marmara versus `>= 37.0°E` Southeast Anatolia / Upper Mesopotamia) clarifies the autosomal boundary across `f4(Han, Target; Reference_Y, Reference_Z)` ([f4_core.tsv](outputs/f4_core.tsv)):

| Target panel | `Anatolia_ImperialRoman` pooled vs Rome (`Z_all` / `Z_tv`) | `Anatolia_ImperialRoman` no Cedit vs Rome (`Z_all` / `Z_tv`) | `Anatolia_West_Aegean` (`<30.5°E`) vs Rome (`Z_all` / `Z_tv`) | `Aegean_Classical_Greek` vs Rome (`Z_all` / `Z_tv`) | `Anatolia_SE_Mesopotamia` (`>=37°E`) vs Rome (`Z_all` / `Z_tv`) | `Anatolia_SE_Mesopotamia` vs `West_Aegean` (`Z_all` / `Z_tv`) |
|---|---:|---:|---:|---:|---:|---:|
| `Erfurt_ME` (`n = 13`) | `+9.70` / `+6.20` | `-0.69` / `+0.35` | `-2.79` / `-1.83` | `-0.19` / `-0.16` | `+4.01` / `+1.89` | `+5.55` / `+2.94` |
| `Erfurt_ME_core` (`n = 9`) | `+9.39` / `+6.00` | `-0.70` / `+0.81` | `-2.11` / `-1.24` | `-0.50` / `-0.46` | `+3.19` / `+2.08` | `+4.48` / `+2.79` |
| `Erfurt_EU` (`n = 12`) | `+8.20` / `+5.88` | `-1.01` / `+0.36` | `-1.99` / `-1.17` | `-2.64` / `-0.18` | `+4.46` / `+1.96` | `+5.60` / `+2.75` |
| `Tarrega_West` (`n = 4`) | `+9.02` / `+4.11` | `-0.46` / `-0.89` | `+1.22` / `+0.50` | `+1.53` / `+0.48` | `+6.07` / `+3.56` | `+5.06` / `+3.08` |
| `Tarrega_Iberian` (`n = 3`) | `+9.44` / `+5.52` | `-0.93` / `-0.09` | `+1.80` / `+1.68` | `+1.23` / `+1.07` | `+5.70` / `+3.87` | `+4.11` / `+2.50` |
| `GH_272` (`n = 272`) | `+10.43` / `+5.45` | `-1.05` / `-0.31` | `-1.34` / `-1.49` | `-0.48` / `-0.53` | `+4.55` / `+3.19` | `+4.90` / `+3.75` |
| `Behar_Ashkenazi` (`n = 21`) | `+9.06` / `+4.70` | `-0.86` / `-0.05` | `-0.82` / `-1.41` | `+0.02` / `+0.17` | `+4.82` / `+4.30` | `+4.86` / `+4.74` |
| `Behar_ItalyJew` (`n = 10`) | `+9.04` / `+5.31` | `-0.63` / `+0.76` | `-1.21` / `-0.77` | `+0.76` / `+0.24` | `+4.14` / `+4.00` | `+4.56` / `+4.06` |
| `Behar_Sephardic` (`n = 19`) | `+9.28` / `+4.91` | `-0.73` / `-0.11` | `-0.78` / `-0.70` | `+0.54` / `+0.32` | `+3.67` / `+3.50` | `+3.92` / `+3.59` |
| `Behar_MoroccoJew` (`n = 15`) | `+9.29` / `+4.94` | `-1.11` / `-0.24` | `-1.19` / `-0.37` | `+1.00` / `+0.56` | `+3.82` / `+3.02` | `+4.26` / `+2.83` |
| `Behar_IraqJew` (`n = 10`) | `+8.95` / `+4.74` | `-1.32` / `-0.44` | `-0.80` / `-0.25` | `+4.31` / `+2.76` | `+0.28` / `+1.64` | `+0.64` / `+1.58` |

Pure capture-versus-capture comparisons between Western Aegean/Marmara Anatolia (`n = 37`, `.AG`) and Italian capture references (`Italy_Imperial_Sicily`, `n = 8`, `.AG`; `Italy_Basilicata_LateAntiquity`, `n = 6`, `.AG`) yield complete autosomal parity across all Jewish panels (`Erfurt_ME` vs Sicily `-1.00 / -0.02` TV; vs Basilicata `-0.65 / +0.49` TV; `GH_272` vs Basilicata `+0.47 / +0.65` TV). Conversely, Western/Mediterranean Jewish populations consistently align closer to both `Italy_Imperial_Rome` and `Anatolia_West_Aegean_RomanByz` than to `Anatolia_SE_Mesopotamia`, whereas `Behar_IraqJew` aligns equally with Upper Mesopotamia (`Z_all = +0.28` vs Rome, `+0.64` vs West Aegean) and shifts toward Imperial Rome over Classical Greece (`Z_all = +4.31`, `Z_tv = +2.76`).

### 3. Assay, Outgroup, and Slavic-Shift Controls

- **Slavic shift in modern Greece:** `f4(Han, Russian_DG; PreSlavic_Aegean_Anatolia_Pool, Behar_Greek_All) = +0.000620` (`Z = +8.21`, transversions `Z = +6.38`), and against `Anatolia_West_Aegean_RomanByz` `Z = +5.49` (`Z_tv = +2.66`), documenting post-antique eastern European gene flow into modern Greece relative to ancient Anatolian/Aegean references ([f4_controls.tsv](outputs/f4_controls.tsv)).
- **Paired capture-versus-shotgun tests on identical individuals:** Across all seven paired comparisons (`Erfurt_EU` `I14738/I14740/I14847` `.AG` vs `.SG`; `Tarrega_West` and `Tarrega_Iberian` `Twist` capture vs shotgun `WGS`), `|Z_all| <= 1.53` and `|Z_tv| <= 1.82`.
- **Reference-side capture attraction & Norwich `ATLAS` sensitivity:** Comparing capture versus shotgun Etruscan references (`Italy_IA_Etruscan` `.AG` vs `.SG`) on capture target `Erfurt_ME` detects modest capture-to-capture attraction (`Z_all = -4.43`, `Z_tv = -2.98`), which acts against shotgun `Italy_Imperial_Rome`. On `Norwich_1190` (`.SG`, `ATLAS` pipeline), all-SNP comparisons against capture-only groups exhibit large assay skew (`Anatolia_West_Aegean_AG` vs `Italy_Imperial_Rome`: `Z_all = -12.00`, shrinking to `Z_tv = -3.92`), whereas transversions match the broader European Jewish pattern (`Anatolia_SE_Mesopotamia` vs `West_Aegean`: `Z_all = +4.90`, `Z_tv = +3.45`).
- **Outgroup choice (`Han` vs `Papuan` vs `Mbuti`):** Under `Mbuti`, `f4(Mbuti, Erfurt_ME; Aegean_Classical_Greek, Italy_Imperial_Rome)` shifts to `Z_all = -8.66` (`Z_tv = -5.62`) because `Italy_Imperial_Rome` carries more Basal Eurasian/Near Eastern ancestry relative to `Aegean_Classical_Greek` (`f4(Mbuti, Han; Italy_Imperial_Rome, Aegean_Classical_Greek) Z = +8.44`). `Han` and `Papuan` agree across all primary regional contrasts (`Anatolia_CentralEast_noCedit` and `Anatolia_SE_Mesopotamia` remain positive under all three outgroups).

## Interpretation Bounds

Single-SNP `f4` symmetry tests show that autosomal allele frequencies in medieval Ashkenazi/Sephardic and living Western/Mediterranean Jewish populations remain statistically indistinguishable across Imperial Rome, Late Antique southern Italy/Sicily, Classical Greek colonies, Central Anatolian Plateau Roman burials (excluding Pontic Cedit), and Western Aegean/Marmara Roman–Byzantine burials, separating from Upper Mesopotamia / Southeast Anatolia. These statistics measure shared drift and leave open the exact proportions contributed by Italian, Aegean, and Western Anatolian Jewish communities during late antiquity and the early Middle Ages.

## Verification and Provenance

- [DESIGN.md](DESIGN.md) — pre-registered hypotheses, group rules, controls, and LOO sensitivity protocol.
- [outputs/inputs.tsv](outputs/inputs.tsv) — SHA-256 manifest of all 11 strictly public input files.
- [outputs/allele_qc.tsv](outputs/allele_qc.tsv) — allele-orientation correlations (`Behar` vs `AADR` `Sardinian r = 0.9945`, `Han r = 0.9926`, `Palestinian r = 0.9942`; `GH_272` vs `af_eur r = 0.9795`).
- [outputs/roster.tsv](outputs/roster.tsv) — complete deduplicated ancient/modern AADR roster (`Individual ID` deduplication, `>= 100k` SNPs, `PASS`).
- [outputs/f4_core.tsv](outputs/f4_core.tsv) · [outputs/f4_controls.tsv](outputs/f4_controls.tsv) · [outputs/f4_loo_leverage.tsv](outputs/f4_loo_leverage.tsv) · [outputs/f4_anatolia_individuals.tsv](outputs/f4_anatolia_individuals.tsv)

Run offline verification from the repository root:

```bash
python3 -B medieval_jewish_diaspora/07_aegean_rome_f4/verify.py
```
