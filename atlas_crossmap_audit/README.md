# `atlas-catalog-v1` Cross-Map Jewish/Mediterranean Audit & Tàrrega Bridge (`atlas_crossmap_audit`)

## Main Takeaways

Auditing `genetic-pattern-atlas` (`atlas-catalog-v1`, `12,613` cores across `42/45` networks and all five `GRCh37` maps) against the `jewish` network (`genetic-networks` `5b5f6c49...`) and `11` public Tàrrega burials (`PRJEB107193`) clarifies both what the new atlas unlocks immediately for medieval Jewish genetics and where its current bundle boundaries sit:

1. **Why `atlas-catalog-v1` missed multi-copy Jewish hubs—and what restoring all 32 roots unlocks:** Of `31` linked individuals in the `jewish` panel, `7` Tàrrega profiles (`ROQ2/3/4/5/7/12/13`, involved in `37/197` primary and `65/367` exploratory links) are absent from the initial `45`-panel shared genotype bundle, and `8` Erfurt roots (`I13862/13863/13865/14736/14850/14851/14852/14853`—all `8/8` AADR `ASSESSMENT = Pass`, `431k–831k` SNPs, `7/8` flagged only for low terminal damage on UDG-treated libraries and `I14852.AG.TW` for mild mtDNA contamination `0.954–0.978`) were excluded by the catalog's `review=warning` ceiling. That left `145` Jewish cores (`23` `multi_ge3`, `122` `pair_2`) and `0` multi-copy splits (`fit_multicopy_cluster` requires `k >= 4`). Restoring Tàrrega (`1,145,078/1,145,078` exact SNP match, `619,591/619,591` = `1.000000` polarity concordance on `I13864.AG`) and those `8` Erfurt profiles resolves **`54 / 73` medieval Jewish hubs into `2–4` competing chromosome copies** on raw unimputed transversions (`loco_gain` up to `+79.50`, persisting under leave-out `warning` sensitivity; [`outputs/jewish_multicopy_hubs.tsv`](outputs/jewish_multicopy_hubs.tsv)).
2. **Out-of-fit benchmark & flanking `short_ld` lift:** Scoring the `15` held-out registered Jewish profiles (`7` Tàrrega + `8` Erfurt) against the `145` existing `atlas-catalog-v1` Jewish cores (`21` known overlapping links vs. `2,096` unlinked pairs) recovers known matches at `AUC = 0.8154` on raw core transversions alone, rising to **`0.8337` (`+0.0183`)** when adding `atlas-catalog-v1`'s gated `0.5 cM` flanking `short_ld` templates (`+0.0218` on the `18` held-out Erfurt controls; positive across all three pre-registered weights `w = 0.25, 0.5, 1.0`, while remaining flat/negative on the `4` low-coverage `40–199`-TV controls where flanks lack markers; [`outputs/flank_ablation_jewish.tsv`](outputs/flank_ablation_jewish.tsv)).
3. **Unlinked medieval Jewish cross-site leads surfaced by the catalog:** Calibrating against the held-out positive-control LLR scale (where `TEMPER = 0.25` places true matches at `+0.3` to `+2.4` and top-`0.1%` non-Jewish rank) recovers `5` unlinked two-half OH-depressed leads (`2,514` tests vs. `~0.20` expected at the global null rate): one blind recovery of a previously excluded `16.57 cM` Norwich–Erfurt `ancIBD` segment (`I14853.AG × SB604/SB676`, `chr16:16.88–23.28 Mb`, `flank = +1.64`, `nj_ge = 3/10,090`) plus **four new unlinked Tàrrega–Erfurt / Erfurt candidate loci** (`ROQ2 × I13866/I14740` `chr3:3.14–6.97 Mb`, `nj_ge = 1/10,519`, flat `0.56` OH across both halves; `ROQ4 × I14738/I14740` `chr9:1.62–4.94 Mb`, `nj_ge = 8/10,942`, `oh_ratio = 0.60`; `ROQ7 × I13864/I13869/I14904` `chr12:100.98–113.02 Mb`, `nj_ge = 4/12,232`; `I14850` & `ROQ3` × `I13869/I14740` `chr7:11.36–15.88 Mb`; [`outputs/c1_calibrated_unlinked_leads.tsv`](outputs/c1_calibrated_unlinked_leads.tsv)).
4. **Cross-map non-Jewish ancient screen (`1.58M` tests) reflects aggregate Mediterranean/West-Eurasian affinity, not cryptic pedigree kin:** Across `1,578,417` assessable non-Jewish ancient × Jewish core tests (`14,392` identity-screened profiles) at the empirically calibrated cutoff (`core_llr >= 1.50`, two-half OH `<= 0.80`), `123` candidates clear the gate (`7.8 × 10⁻⁵` rate), enriched `3.9×` in Mediterranean/Levantine/Caucasus/North African panels (`33/2,464 = 13.39 / 1k`) and `2.7×` in Europe/Steppe (`65/7,042 = 9.23 / 1k`) over non-West-Eurasian negative controls (`10/2,910 = 3.44 / 1k`), with `11/98,347` (`1.1 × 10⁻⁴`) calibrated hits for Tàrrega × `14,166` non-Jewish cores led by `ROQ2 × Değirmendere` (`chr7:4.31–8.79 Mb`, `oh_ratio = 0.4269`). Because global extreme-tail draws from pre-contact Americas and Neolithic China still reach `core_llr = 2.45–2.47` across `1.58M` comparisons, no single non-Jewish ancient genome separates as recent family kin, and direct raw-TV audits of the `10` cosine-flagged cross-map core pairs show that global-`mu` profile cosine is inflated by Out-of-Africa / West-Eurasian allele-frequency divergence (`median_pair_oh_ratio = 0.855–1.160` on `8/10` pairs).

---

## Supporting Summaries

### Module A & D — Coverage Reconciliation & Flanking `short_ld` Ablation

Full ledgers: [`outputs/coverage_audit.tsv`](outputs/coverage_audit.tsv), [`outputs/coverage_summary.tsv`](outputs/coverage_summary.tsv), [`outputs/flank_ablation_jewish.tsv`](outputs/flank_ablation_jewish.tsv).

| Stratum (held-out registered Jewish profiles × `145` Jewish cores) | Pairs | Known pos | Unlinked | Core AUC | Blend `w=0.25` | Blend `w=0.50` (`Δ`) | Blend `w=1.00` | Median pos / neg `core_llr` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `all_heldout_registered` (`n_obs_tv >= 40`) | `2,117` | `21` | `2,096` | `0.8154` | `0.8264` | **`0.8337` (`+0.0183`)** | `0.8244` | `+0.333 / -1.219` |
| `high_cov_ge200` | `1,559` | `17` | `1,542` | `0.8190` | `0.8320` | **`0.8373` (`+0.0183`)** | `0.8317` | `+0.333 / -1.543` |
| `low_cov_40_199` | `558` | `4` | `554` | `0.9537` | `0.9373` | `0.9201` (`-0.0336`) | `0.8583` | `+0.572 / -0.595` |
| `tarrega_registered_only` | `957` | `3` | `954` | `0.8857` | `0.8836` | `0.8859` (`+0.0002`) | `0.8819` | `+0.970 / -1.220` |
| `erfurt_warning_only` | `1,160` | `18` | `1,142` | `0.8005` | `0.8148` | **`0.8224` (`+0.0218`)** | `0.8113` | `+0.304 / -1.216` |

### Module C1 — Five Calibrated Unlinked Medieval Jewish Leads (`both_halves_oh_depressed = 1`)

Full table: [`outputs/c1_calibrated_unlinked_leads.tsv`](outputs/c1_calibrated_unlinked_leads.tsv). All five clear `core_llr >= 1.00`, `h1 > 0.15`, `h2 > 0.15`, top `0.5%` non-Jewish rank, and two-half raw-TV OH depression (`<= 0.80` per half); review-only candidates, not promoted to network links.

| Target | Core vertex (`chrom:Mb`) | Core contributors | `n_tv` | `core_llr` | `flank` | Non-Jewish `>=` rank | Best raw-TV OH (`h1` / `h2` ratio) | Prior record in `jewish-genetics` |
|---|---|---|---:|---:|---:|---:|---|---|
| `ROQ2` | `vtx_ef66cb21ceebe20b` (`chr3:3.14–6.97`) | `I13866, I14740` | `345` | `+1.895` | `0.614` | `1 / 10,519` | `43/449 = 0.563` (`0.562 / 0.564`) vs `I14740` | None (`0` mentions; `ind=0`) |
| `I14853.AG` | `vtx_b553620d39bdc855` (`chr16:16.88–23.28`) | `SB604, SB676` | `162` | `+1.465` | `1.637` | `3 / 10,090` | `17/223 = 0.651` (`0.662 / 0.633`) vs `SB604` | Blind recovery of `14/norwich/228` (`16.57 cM` `ancIBD`, failed `reserved.tsv`) |
| `ROQ4` | `vtx_0070c804ab6f39a0` (`chr9:1.62–4.94`) | `I14738, I14740` | `396` | `+1.451` | `0.310` | `8 / 10,942` | `56/540 = 0.603` (`0.558 / 0.648`) vs `I14740` | None (`0` mentions; `ind=1`) |
| `ROQ7` | `vtx_2f0dff988315d36a` (`chr12:100.98–113.02`) | `I13864, I13869, I14904` | `256` | `+1.422` | `0.000` | `4 / 12,232` | `19/171 = 0.689` (`0.775 / 0.555`) vs `I13869` | None (`0` mentions; `ind=1`) |
| `I14850.AG` | `vtx_c9baef0c0efce7c3` (`chr7:11.36–15.88`) | `I13869, I14740` | `176` | `+1.138` | `0.222` | `9 / 10,194` | `7/132 = 0.425` (`0.118 / 0.751`) vs `I13869` | None at this locus (`ROQ3` also hits same core at `+1.020`, `flank=1.019`) |

### Module C3 — Highlighted Multi-Copy Medieval Jewish Hub Splits (`54 / 73` Resolved)

Full 73-hub table: [`outputs/jewish_multicopy_hubs.tsv`](outputs/jewish_multicopy_hubs.tsv). Hvar controls (`I33809`, `I33893`) separate into their own copy whenever present.

| Locus (`GRCh37` `cM`) | `k` | Copies (`no-warn`) | `loco_gain` (`no-warn`) | Within → Between raw-TV OH | Fitted copy partition |
|---|---:|---|---:|---|---|
| `chr11:26–38` | `10` | `4` (`3`) | `+79.50` (`+68.53`) | `0.1194 → 0.1516` | `(I13867,I14741,SB604,SB676)` \| `(I13866,I14736)` \| `(I14740,I14847)` \| `(I33809,I33893)` |
| `chr5:160–172` | `11` | `4` (`4`) | `+54.91` (`+56.33`) | `0.1255 → 0.1477` | `(I13865,I13867,I14851,I14897,SB604)` \| `(I13864,I14738)` \| `(I33809,I33893)` \| `(SB605,SB676)` |
| `chr5:60–72` | `13` | `4` (`4`) | `+51.95` (`+56.29`) | `0.1337 → 0.1552` | `(I14736,I14741,I14903,SB604,SB605,SB676)` \| `(I13863,I13867,I14851)` \| `(I33809,I33893)` \| `(ROQ13,ROQ2)` |
| `chr10:138–150` | `13` | `4` (`2`) | `+42.82` (`+22.19`) | `0.0957 → 0.1214` | `(I13865,I14738,SB604,SB676)` \| `(I14850,I14853,I33893,ROQ7)` \| `(I13862,I14852,I33809)` \| `(I13866,I14847)` |
| `chr11:50–62` | `4` | `2` (`NA`) | `+36.50` | `0.0815 → 0.1346` | `(I14740,I14847)` \| `(SB604,SB676)` |
| `chr13:68–80` | `9` | `3` (`2`) | `+34.85` (`+18.88`) | `0.1376 → 0.1680` | `(I13863,I13866,I14852)` \| `(I14738,I33809,I33893)` \| `(ROQ7,SB605,SB676)` |
| `chr12:92–104` | `9` | `2` (`3`) | `+30.75` (`+34.22`) | `0.1382 → 0.1772` | `(I13863,I14851,I14852,ROQ4,ROQ7,SB604,SB676)` \| `(ROQ13,ROQ2)` |
| `chr4:88–100` | `8` | `4` (`1`) | `+25.85` | `0.0885 → 0.1400` | `(I13863,I14903)` \| `(I14847,I14904)` \| `(I14850,I14853)` \| `(ROQ4,SB604)` |

*(At `k = 3`, `fit_multicopy_cluster` cannot split into two `>= 2`-member copies; direct pairwise raw-TV OH across `chr14:42–54 cM` (`I14851 × ROQ7 × SB604`) is uniformly low [`0.071–0.090`], consistent with a single shared copy, while `chr6:104–113 cM` (`I13865 × ROQ4 × R3359`) averages `0.117–0.167` over the wider `9 cM` window containing the shorter `3.23–5.99 cM` overlap.)*

### Module B1, B2 & C2 — Cross-Map Non-Jewish Screens

- **B1 (`outputs/b1_flagged_raw_tv_audit.tsv`):** Of `8,399` overlapping Jewish × non-Jewish core pairs (`>= 4 cM`), `10` cleared the profile-cosine / interior-`short_ld` filter; `2` were Hvar control cores (`I33809, I33893`), and `6/8` remaining medieval Jewish pairs showed background raw-TV OH (`median_pair_oh_ratio = 0.855–1.160`, including `#1` cosine pair `I13867/SB604/SB605 × Etruscan Tarquinia TAQ001/017/024` at `0.8551`), indicating that global-`mu` profile cosine tracks broad West Eurasian divergence rather than shared IBD. Two European overlaps showed lower median raw-TV OH (`chr18:71.6–74.1 Mb` `I14741/SB676 × NDW010/030/189` at `0.5865`; `chr2:129.5–132.5 Mb` near the `LCT` sweep region `I14897/SB604/SB676 × RISE1164/1165` at `0.4963`).
- **B2 (`outputs/b2_calibrated_nonjewish_hits.tsv`):** At the empirically calibrated cutoff (`core_llr >= 1.50`, two-half OH `<= 0.80`), `123 / 1,578,417` assessable pairs passed (`7.8 × 10⁻⁵`): `13.39 / 1k` in Mediterranean/Levantine/Caucasus/North African panels (`33/2,464`) and `9.23 / 1k` in Europe/Steppe (`65/7,042`) versus `3.44 / 1k` in non-West-Eurasian negative controls (`10/2,910`). Because individual tail hits from negative-control Americas/East Asia reach `core_llr = 2.45–2.47`, these scores reflect aggregate regional haplotype sharing rather than recent non-Jewish pedigree relatives.
- **C2 (`outputs/c2_calibrated_tarrega_nonjewish.tsv`):** Across `98,347` assessable `11 Tàrrega × 14,166 non-Jewish core` tests, `11` (`1.1 × 10⁻⁴`) passed the calibrated gate (comparable to the B2 global tail rate), led by `ROQ2 × Değirmendere` (`punic_greek_med`, `chr7:4.31–8.79 Mb`, `core_llr = 2.949`, `oh_ratio = 0.4269`).

---

## Reproduction & Verification

Run the offline verifier from the repository root (standard library only):

```sh
python3 -B atlas_crossmap_audit/verify.py
```

Full compute replay on `geekom` (`46s` + `44s`, `OPENBLAS_NUM_THREADS=1`, read-only verified inputs): see [`DESIGN.md`](DESIGN.md) and [`outputs/inputs.tsv`](outputs/inputs.tsv).
