# Reproducing the Marmara chromosome 18 study

The [study design](DESIGN.md) fixes the comparison intervals, the boundary search, the two reference choices, simulations and regional tests. We added the [moving-window check](SLIDING.md) after examining the fixed-half scores and before computing the moving-window results. The [input register](outputs/inputs.tsv) records both decisions, earlier evidence, software, archived source files and count arrays by revision and SHA-256.

## Verify a checkout

Run the compact checks from this directory in the research repository. They use the Python 3.11 or newer standard library, the files here and the earlier tables in this repository.

```sh
python3 -B verify.py
sha256sum --quiet -c CHECKSUMS.sha256
```

The verifier checks the input identities, sample records, related groups, earlier discoveries, score splits, empirical thresholds, control counts, simulation ranges, ranks, coverage and priority decisions. It reconstructs the [outcome](outputs/outcomes.tsv) and [assay](outputs/assays.tsv) summaries. The two [recorded executions](outputs/replay.tsv) matched on all 17 numerical tables. The same observations and seeds underlie both executions.

For the additional source checks, set `KINSHIP_REPO` to the checkout of [Ancient DNA Cross-Site Kinship](https://github.com/dgoldman0/adna-cross-site-kinship/tree/a17edcfdd4a64b33bf849d6ce3001c61ebfd8793/03_adaptive_kinship) containing the pinned likelihood code. Set `ARC` to the original Data S1 workbook from [The genetic history of the Southern Arc](https://doi.org/10.1126/science.abm4247). The check rebuilds the three source tables in a temporary directory from the workbook and both Git histories.

```sh
python3 -B verify.py --sources "$KINSHIP_REPO" "$ARC"
```

## Recalculate from the public observations

Preserve a copy of the deposited results. In a fresh working copy run the following command to check and stage the required sources.

```sh
python3 -B prepare.py "$KINSHIP_REPO" "$ARC"
```

Use an isolated compute folder containing the Python files, `work/source` and the three tables `outputs/people.tsv`, `outputs/burials.tsv` and `outputs/inputs.tsv`. The following three variables refer to working directories containing previously prepared public data.

| Variable | Required contents |
|---|---|
| `HISTORICAL` | [Eastern survey](../02_historical_search/README.md) working directory with `wide/panel.npz` and `late/panel.npz` |
| `WOMAN` | [Zeytinliada reconstruction](../07_erfurt_zeytinliada/REPRODUCTION.md) working directory with `I14820.npy` |
| `INFANT` | [İznik reconstruction](../08_iznik_infant/REPRODUCTION.md) working directory with `I14844.npy` and `map.npz` |

Use Python 3.13.18 and NumPy 2.5.5 to match the numerical environment. Each run verifies the files, compares the 130-person panel to the corresponding rows of the 392-person panel, checks the genetic map and reproduces the earlier likelihoods and read conflicts. The archive stores one allele per site. The two focal count arrays retain filtered observations on 1,145,078 grid markers plus 98,453 additional markers. The earlier studies describe alignment filtering, read group checks, damage and contamination records and the original public files. This calculation requires no alignment retrieval or new imputation.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
for dest in outputs work/repeat
do
    nice -n 15 python3 -B run.py "$HISTORICAL" "$WOMAN" "$INFANT" --out "$dest"
done
python3 -B verify.py --compare work/repeat
```

Return all compact output tables to the working copy and repeat the checkout verification against the deposited checksums. On the shared GEEKOM each complete pass took 5.4 seconds with a single low-priority process using about 490 MiB at peak. A third execution with the final input register reproduced all 17 tables.

## Reading the calculations

### Pair scores

The earlier study used two spaced marker sets, one selected from the positions left over by the first. We rebuild both in chromosome order. The [18 original summaries](outputs/reproduction.tsv) cover the two sets and all unused positions from the first selection across three regions and two marker classes. The mixed reference has 43 family representatives. The regional comparison removes the boy's family, leaving 42 Anatolian representatives. The two sets of reference people overlap. The [reference lists](outputs/references.tsv) identify each role.

At sites with reads for both individuals and at least 14 reference calls including at least two of each allele, the pinned model integrates genotype likelihoods over founder allele probabilities. It uses a beta distribution with half a count added to each allele and 1% read error. We limit per-position log ratios to ±3. We sum these values on each set and use the smaller sum for the paired comparison. Transversion sums include both sets. The other markers in [the score table](outputs/read_scores.tsv) exclude both sets. They remain correlated with the selected positions. Each random spacing draw visits candidate markers in random order over 49–59.5 cM plus a 0.02 cM margin per side, keeping each position compatible with those already selected. We check transversions within each draw.

Intervals include the start and exclude the end. The [genome controls](outputs/windows.tsv) use 10.5 cM blocks, stepping by the full block width. The four lengths yield 99 possible shorter intervals per block. Scores use the same minimum spacing on both sides of each comparison. The chromosome 6 and 8 exclusions are 25–35 and 7–13 megabases respectively. We also exclude the target and a 10.5 cM flank on both sides. The 95th percentile uses the higher observed value at a fractional index. Density matching uses the number of markers across both sets for the whole 10.5 cM block. The regional comparison assesses the coordinates selected by the mixed search against the best regional score in every control block.

The [subsequent comparison](outputs/moving.tsv) holds length at 5.25 cM and permits up to 22 starts per block. One chromosome 15 block has only 15 starts with markers because of a map gap. The [genome-wide sweep](outputs/sliding.tsv) also permits starts crossing block boundaries. We compare the lower of the two scores for each reference to that reference's fixed first-half result. The [five strongest other regions](outputs/strongest.tsv) are ranked by their smaller margin relative to the two focal scores. After each selection we remove starts overlapping that region. The comparison reuses prior observations and does not model the original selection of the pair.

### Detection and localization

For each of the [insertion experiments](outputs/insertions.tsv) we generate reads on the union of the mixed spaced sets at their actual depths. At each position we sample a frequency from the fitted beta distribution and four founder alleles. Inside the insert, the two focal people receive the same first allele. Their other allele remains independent conditional on frequency. We generate reads at 1% or 2% error, rescore with the same 1% model and repeat the search over all 99 candidates. The first batch in each scenario is checked against the original single-profile likelihood calculation.

For background we use 1,024 trials to choose the threshold and the remaining 1,024 to evaluate it. Each inserted case uses 2,048 trials. The empirical threshold instead uses the 95th percentile of the mixed search maxima at comparable marker densities. Localization requires the overlap to cover at least half of each length. The simulated backgrounds lack linkage and may make a true stretch easier to recognize than in the regional population. The full 10.5 cM simulations test the behavior of the shorter search inside a longer inherited stretch.

### Regional comparisons

We reconcile every Anatolian sample with the [earlier public study records](../../diaspora_survey/outputs/people.tsv) for date, assay, identity, genome build, quality and release status. The 41 later people come from 35 family groups. The 39 comparisons include 36 people with 1240k capture and three with shotgun data. We keep flagged records visible and report ranks with and without them. The 31 primary and 46 expanded frequency representatives each come from an earlier family outside the 41-person set. Both are geographically broad proxies. The earlier population need not have had the same allele frequencies as Ottoman Marmara.

To predict alleles, we require at least six reads at each focal genotype and a likelihood at least 20 times the runner-up. We omit opposing homozygotes, double heterozygotes and observations of a third base. The remaining homozygous genotype determines the necessary allele if a copy really is shared. The [assignment counts](outputs/assignments.tsv) include all losses. The predictions are conditional on the pair sharing a copy. They provide no independent phase information.

Let `f` be the frequency of the predicted allele after adding one half to each reference allele count. A single archived observation matches with probability `q0 = 0.01 + 0.98 f` under background and `q1 = (0.99 + q0) / 2` under carriage of one copy. The score adds the log likelihood ratio for matches and mismatches. Its normalized value subtracts the expected background score and divides by the difference between the two expectations. [Ranks](outputs/regional.tsv) use the normalized value to compare different marker coverage. The empirical comparison and the follow-up rule use the original log ratio. At least 40 observations, eight transversions and ten observations per half are required.

The [sampling experiments](outputs/sampling.tsv) draw independent single alleles from each model at the comparison person's typed positions. Scoring retains correlations in the real observations, which the simulations omit. The [regional maxima](outputs/panel_controls.tsv) use only covered comparisons, repeating allele prediction on every block's first half and on its own shorter winner. Blocks with no covered comparisons contribute no maximum. The [decision table](outputs/priorities.tsv) applies the original evidence requirements before considering further reads. The second half and full region serve as context because the two source people have multiple opposing genotypes there.
