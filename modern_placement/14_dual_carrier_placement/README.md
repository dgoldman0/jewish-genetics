# Single-hop placement versus dual-carrier concordance

Modern placement in the Erfurt and Tàrrega network separates into two distinct regimes with different specificity. In **single-hop placement**, a 12-centimorgan (cM) window shared by a modern pair matches one medieval burial directly, and the search steps once along a measured medieval segment overlapping that window by at least 4 cM to a second historical person, with no requirement that the modern window match that second burial directly. Under matched reassignment within site, population stratum, and direct assay, single-hop reach remains sensitive to individual hubs: undirected calendar-compatible traversal gives 192 participants against a reassignment mean of 161.6 (`p = 0.0445`) on the full panel, falling to 129 against 124.3 (`p = 0.3319`) when Erfurt burial `I14903.AG` is held out.

**Dual-carrier same-locus concordance** adds the second direct match: the same frozen modern seed matches both medieval burials independently, and those two burials share a measured medieval segment overlapping the same window by at least 4 cM. That stricter requirement yields **16 modern–medieval quartets across 9 distinct genomic loci on 8 chromosomes and 23 living Bray participants**, compared with `1.96` quartets, `1.20` loci, and `3.07` participants under matched reassignment (`p = 0.0002` across all three metrics). The enrichment persists after removing singleton reassignment blocks (`8` loci against `0.87`, `p = 0.0003`) and after holding out `I14903.AG` (`3` loci against `0.62`, `p = 0.0097`). On high-confidence GLIMPSE2 diploid genotypes (`GP >= 0.99`), all **16 of 16 quartets** (`9 of 9` loci) favor a single shared chromosome copy over opposite-copy inheritance in the middle burial across all markers, and **8 of 9 loci** favor one shared copy on transversions alone.

## Single-hop placement under undirected traversal

[Study 11](../../historical_network/11_calibration/README.md) tested single-hop placement under monotone burial-mean ordering (`mean_ce(B) <= mean_ce(A)`), yielding 122 extended participants at 4 cM against a matched-reassignment mean of 110.3 (`p = 0.2254`). Contemporaneous burials at Erfurt and Tàrrega have overlapping radiocarbon ranges with slight midpoint differences, so monotone midpoint ordering drops valid medieval links in one direction.

To separate that ordering rule from single-hop specificity itself, [reassignment.py](reassignment.py) evaluates undirected single-hop traversal across all measured non-reserved historical links using the same 10 site/stratum/assay blocks from [Study 11](../../historical_network/11_calibration/outputs/blocks.tsv) (`9,999` draws, seed `1348`). In the [undirected table](outputs/undirected.tsv), allowing both directions raises observed reach at 4 cM from 122 to 192 participants (`p = 0.0445`, with `p = 0.0114` at 7 cM). Holding out `I14903.AG` symmetrically from entries, links, and its reassignment block removes that separation at every threshold.

| Minimum overlap | Full panel observed | Full reassignment mean (95% interval) | Full upper-tail `p` | Holdout `I14903.AG` observed | Holdout mean (95% interval) | Holdout upper-tail `p` |
|---|---:|---:|---:|---:|---:|---:|
| 4 cM | 192 | 161.6 (132–197) | 0.0445 | 129 | 124.3 (103–152) | 0.3319 |
| 6 cM | 167 | 137.3 (109–168) | 0.0301 | 107 | 102.7 (83–125) | 0.3484 |
| 7 cM | 159 | 123.5 (95–154) | 0.0114 | 100 | 90.2 (72–113) | 0.1903 |
| 8 cM | 141 | 113.2 (87–139) | 0.0202 | 89 | 79.3 (63–99) | 0.1750 |
| 10 cM | 110 | 80.7 (54–108) | 0.0181 | 60 | 49.9 (36–67) | 0.1292 |
| 12 cM | 55 | 47.2 (32–64) | 0.2125 | 31 | 31.1 (21–42) | 0.5193 |

In a bottlenecked community with dense local sharing, stepping once from a single matched burial onto any overlapping medieval link frequently lands on a connected relative by network geometry alone. Single-hop placement identifies candidate loci for inspection and leaves carrier specificity open.

## Dual-carrier same-locus concordance and leave-one-out controls

Requiring the same frozen modern seed to match *both* linked burials directly on their overlapping interval reduces the reassignment background by more than 20-fold. Across the canonical panel, [trios.tsv](outputs/trios.tsv) records **16 concordant quartets** spanning **9 distinct 10 cM genomic loci** across 8 chromosomes (`1, 2, 4, 5, 6 [×2], 8, 10, 22`) and **23 distinct Bray Ashkenazi participants**.

In the [sensitivity table](outputs/sensitivity.tsv), ignoring interval coordinates (`any_chrom_control`, requiring only that the two matched burials share a measured link somewhere in the genome) produces 51 trios against a reassignment mean of 43.90 (`p = 0.1863`) and 72 participants against 61.02 (`p = 0.0733`), with 31 distinct 10 cM bins against 23.47 (`p = 0.0048`) reflecting hub degree across chromosomes. Requiring same-locus overlap of at least 4 cM drops the reassignment null by more than 20-fold (`43.90` to `1.96` trios; `23.47` to `1.20` loci) while retaining 16 trios and 9 loci (`p = 0.0002`).

| Scenario | Excluded burial | Movable blocks only | Overlap rule | Obs. trios (null mean) | Trios `p` | Obs. loci (null mean) | Loci `p` | Obs. participants (null mean) |
|---|---|---:|---|---:|---:|---:|---:|---:|
| Any-chromosome control | none | 0 | any chrom | 51 (43.90) | 0.1863 | 31 (23.47) | 0.0048 | 72 (61.02) |
| Full same-locus | none | 0 | `>= 4 cM` | 16 (1.96) | 0.0002 | 9 (1.20) | 0.0002 | 23 (3.07) |
| Full same-locus | none | 0 | `>= 8 cM` | 15 (1.78) | 0.0003 | 8 (1.02) | 0.0003 | 22 (2.72) |
| Movable origins | none | 1 | `>= 4 cM` | 15 (1.62) | 0.0003 | 8 (0.87) | 0.0003 | 21 (2.40) |
| Movable origins | none | 1 | `>= 8 cM` | 14 (1.44) | 0.0006 | 7 (0.69) | 0.0006 | 20 (2.04) |
| Holdout `I14903.AG` | `I14903.AG` | 0 | `>= 4 cM` | 3 (0.62) | 0.0097 | 3 (0.62) | 0.0097 | 6 (1.23) |
| Holdout `I14903.AG` (movable) | `I14903.AG` | 1 | `>= 4 cM` | 2 (0.29) | 0.0307 | 2 (0.29) | 0.0307 | 4 (0.58) |
| Holdout `I14741.AG.TW` | `I14741.AG.TW` | 1 | `>= 4 cM` | 7 (0.77) | 0.0002 | 6 (0.61) | 0.0002 | 13 (1.38) |
| Holdout `I13863.AG.TW` | `I13863.AG.TW` | 1 | `>= 4 cM` | 12 (1.93) | 0.0002 | 6 (0.77) | 0.0002 | 16 (2.53) |
| Holdout `I14850.AG` | `I14850.AG` | 1 | `>= 4 cM` | 13 (1.43) | 0.0024 | 6 (0.68) | 0.0024 | 18 (2.02) |
| Holdout `I14903 + I14741` | both | 0 | `>= 4 cM` | 3 (0.53) | 0.0069 | 3 (0.53) | 0.0069 | 6 (1.05) |

Two sensitivity details warrant direct tracking. First, `I14852.AG.TW` (and `I14897.AG.TW`) form singleton reassignment blocks of size 1 in Study 11, so restricting to movable origins (`block size >= 2`) excludes the Tàrrega–Erfurt chromosome 1 quartet (`ROQ7 × I14852`) and leaves 8 movable loci (`p = 0.0003`). Second, `I14903.AG` participates in 6 of the 9 loci (`chr 2, 4, 6a, 6b, 8, 22`). Holding out `I14903.AG` leaves 3 loci (`ROQ7 × I14852` on chr 1, `I14740.SG × I14850.AG` on chr 5, and `I14850.AG × I14853.AG` on chr 10) against a reassignment mean of `0.62` (`p = 0.0097`; `2` against `0.29`, `p = 0.0307` restricted to movable blocks).

## Diploid single-copy checks across all 9 loci

A dual-carrier overlap on pseudo-haploid screens can still occur if a middle individual carries the modern segment on one parental chromosome and the second medieval relative's segment on the opposite chromosome ($H_{\text{2copy-A}}$ or $H_{\text{2copy-B}}$), or if the modern and medieval pairs share independent haplotypes ($H_{\text{sep}}$). Using [diploid_check.py](diploid_check.py), we tested every concordant quartet with archived GLIMPSE2 diploid calls (`GP_max >= 0.99` in both medieval genomes; `I14740.SG` maps to its capture assay record `I14740.AG` in the HDF5 archive) and the public Bray Ashkenazi array (`BB.npz`, `467` individuals).

Before scoring any locus, [polarity.tsv](outputs/polarity.tsv) aligned every overlapping physical coordinate against `v66.p1_2M_compatibility.aadr.patch.PUB.snp` (`40,759` matched sites across the 8 chromosomes) and checked allele coding directly against raw pseudo-haploid `I14903.AG` calls (`0.9972–1.0000` agreement across `10,038` high-confidence homozygous sites; Bray-to-1000G allele-frequency correlation `r = 0.886–0.903`).

| Chr | Overlap (cM) | Medieval pair | Quartets (Bray IDs) | `n99` | 4-way `IBS0` (`c4`) | Longest clean core | All-site `LLR_1v2` | TV `LLR_1v2` (`TV n99`) | Bray zero-conflict (`/467`) |
|---:|---|---|---|---:|---|---:|---:|---:|---:|
| 1 | `90.35–99.00` (`8.65`) | `I14852.AG.TW × ROQ7` | 1 (`B0124, B0417`) | 143 | `0` | `8.65 cM` | `+89.00` | `+3.37` (`22`) | 2 |
| 2 | `137.00–148.00` (`11.00`) | `I13863.AG.TW × I14903.AG` | 1 (`B0325, B0377`) | 233 | `3` (right edge) | `9.72 cM` | `+98.14` | `+2.83` (`39`) | 1 |
| 4 | `22.65–33.00` (`10.35`) | `I14741.AG.TW × I14903.AG` | 5 (`B0025, B0222, B0246, B0247, B0379, B0413`) | 173–174 | `0` (`4/5`), `1` (`S10024` left edge) | `10.30–10.35 cM` | `+90.10` to `+109.26` | `+19.72` to `+32.93` (`41–42`) | 11 |
| 5 | `135.01–145.00` (`9.99`) | `I14740.SG × I14850.AG` | 1 (`B0186, B0189`) | 198 | `1` (right edge) | `7.08 cM` | `+138.43` | `+6.49` (`24`) | 1 |
| 6 | `60.07–69.00` (`8.93`) | `I14741.AG.TW × I14903.AG` | 3 (`B0107, B0197, B0410`) | 96–97 | `0` (`3/3`) | `8.93 cM` | `+32.41` to `+43.30` | `-0.51` to `-0.38` (`16`) | 5 |
| 6 | `113.00–123.93` (`10.93`) | `I13868.AG × I14903.AG` | 1 (`B0046, B0393`) | 374 | `7` (1 left, 6 right edge) | `6.79 cM` | `+168.30` | `+22.71` (`57`) | 1 |
| 8 | `129.00–141.00` (`12.00`) | `I13863.AG.TW × I14903.AG` | 2 (`B0201, B0263, B0300`) | 168 | `0` (`S19980`), `2` (`S19982` right edge) | `11.47–12.00 cM` | `+23.05` to `+27.93` | `+5.58` to `+7.69` (`29`) | 3 |
| 10 | `132.42–137.00` (`4.58`) | `I14850.AG × I14853.AG` | 1 (`B0025, B0332`) | 112 | `0` | `4.58 cM` | `+38.78` | `+1.88` (`18`) | 4 |
| 22 | `31.35–42.00` (`10.65`) | `I14736.AG × I14903.AG` | 1 (`B0143, B0442`) | 220 | `4` (right edge) | `8.76 cM` | `+46.18` | `+13.73` (`42`) | 2 |

Four observations from [diploid.tsv](outputs/diploid.tsv), [breakpoints.tsv](outputs/breakpoints.tsv), and [carriers.tsv](outputs/carriers.tsv) define the diploid signal and its limits:

- **Single-copy likelihood preference:** Every medieval segment has `0` opposite homozygotes between `A` and `B`. All **16 of 16 quartets** (`9 of 9` loci) favor one shared chromosome copy over opposite-copy inheritance (`LLR_1v2 = +23.05` to `+168.30`) and over independent modern and medieval shared copies (`LLR_1vs = +27.57` to `+69.33`).
- **Zero-conflict windows and edge breakpoints:** Five of 9 loci (`10 of 16` quartets) show zero 4-way opposite homozygotes across the entire overlap window (`4.58–12.00 cM`). At the cross-site Tàrrega–Erfurt locus on chromosome 1 (`ROQ7 × I14852`), `B0124` and `B0417` are the sole `2 of 467` Bray participants with zero conflicts against the medieval pair (`0 of 465` outside them; background median `12.0`). On the remaining `6 of 16` quartets, every 4-way conflict sits at the left or right boundary of the window, leaving unbroken zero-conflict cores of `6.79–11.47 cM` consistent with historical recombination breakpoints.
- **Transversion replication and boundaries:** Eight of 9 loci favor 1-copy over 2-copy inheritance on transversions alone (`TV LLR_1v2 = +1.88` to `+32.93`). The exception is chromosome 6 (`60.07–69.00 cM`, `I14741 × I14903`), where all three seeds have `0` conflicts across `16` high-confidence transversions and positive `TV LLR_1vs` (`+0.89` to `+3.28`) alongside slightly negative `TV LLR_1v2` (`-0.51` to `-0.38`). On chromosome 5 (`I14740 × I14850`), `TV LLR_1v2` is `+6.49` and `TV LLR_1vs` across the 24 transversions (including the single conflict at `142.083 cM`) is `-0.06`.
- **Interpretive scope:** Summed log-likelihood ratios across linked markers compare relative model fit under $\epsilon = 0.005$ and Bray allele frequencies, leaving calibrated posterior odds unestimated. Across roughly 20–24 generations in a bottlenecked founder community, survival of a shared 4.6–12.0 cM chromosome copy indicates a medieval family haplotype preserved into the living Ashkenazi sample, leaving lineal descent from a particular buried individual unresolved.

## Reproduction and verification

[DESIGN.md](DESIGN.md) records the comparison rules and identifiability limits, and [inputs.tsv](outputs/inputs.tsv) pins the SHA-256 digests of all public inputs. From this directory, the first command verifies all saved tables and input digests with Python alone; the second replays all `9,999` matched reassignments against the pinned public panel:

```sh
python3 -B verify.py
python3 -B verify.py --panel /path/to/jewish.jsonl
```

To regenerate the reassignment tables from the pinned panel and Study 11 blocks, run `python3 -B reassignment.py --panel /path/to/jewish.jsonl --out outputs`. To regenerate the diploid tables on a host holding the public Bray array (`BB.npz`), historical matrix (`medieval_jewish_and_hist_2m.npz`), `AADR v66.p1` marker table (`v66.p1_2M_compatibility.aadr.patch.PUB.snp`), and archived `GLIMPSE2` `ch*.h5` files, run:

```sh
python3 -B diploid_check.py \
  --trios outputs/trios.tsv \
  --bb /path/to/BB.npz \
  --matrix /path/to/medieval_jewish_and_hist_2m.npz \
  --snp /path/to/v66.p1_2M_compatibility.aadr.patch.PUB.snp \
  --h5-dir /path/to/ancibd_h5 \
  --out outputs
```
