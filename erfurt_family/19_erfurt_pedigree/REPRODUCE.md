# Reproducing the Erfurt pedigree comparison

## Verify the archived results

Run `python3 -B verify.py` here with Python 3.11 or later. It checks the [original design](DESIGN.md) at `eb23b59`, the [supplement](SUPPLEMENT.md) at `26e014c` and all 15 tabular files. It recalculates the leading models, score differences, omission totals and recovery counts from the archived rows. This check requires only the standard library. The raw marker calls stay on the compute host.

Run `python3 -B verify.py --sources` to reconstruct the [primary ledger](outputs/inputs.tsv) and [software replay ledger](outputs/package.tsv) from local Git objects. It writes source copies to the ignored `work/inputs/` directory. The three public repositories must be siblings under their recorded names. The Jewish studies supply the original family search, sample records, marker checksums and public archive identities at `f37df9f`. Genetic Network Discovery supplies the panel and search at `81b142b`. The joint model comes from the ancient DNA project at `cb9f3ee`. The new Genetic Kinship package at `b8868d5` uses the same Discovery source. The staging script checks that source tree for differences.

## Rebuild the comparison from public observations

The upstream archive is the Allen Ancient DNA Resource v66.p1, GRCh37. The Erfurt sequence study is PRJEB53475. The input ledger gives SHA-256 digests for the local public matrix and annotation. `prepare.py` expects the matrix relative to `~/jewish-genetics/` and the annotation in `~/adna-cross-site-kinship/02_pacific/work/`. It checks both files and the staged sources before reading the genotypes.

Run `python3 -B stage.py` and `python3 -B package.py` in the local study directory. Copy the two plans, Python scripts, `run.sh`, `outputs/*.tsv` and `work/inputs/` to a fresh study folder under `~/jewish-genetics/` on the workstation, preserving relative paths. The commands below use Python 3.13.18, NumPy 2.5.5 and g++ 15.2.0. The wrapper sets one numerical thread, low CPU and disk priority, a local temporary directory and a restrictive file mask. Each command that writes results requires a new destination under `work/`.

```bash
set -e
bash run.sh prepare.py prep
bash run.sh simulate.py prep
bash run.sh compare.py prep fit
bash run.sh simulate.py prep calibration
bash run.sh followup.py prep fit supplement
for directory in prep fit calibration supplement
do
    for file in "work/$directory"/*.tsv
    do
        cmp "$file" "outputs/${file##*/}"
    done
done
bash run.sh verify.py
```

The first simulation command times 16 families. On GEEKOM it took 0.19 seconds for the simulation loop. The main loop took about 4.5 seconds for 512 families. The entire analysis used cached data. Two complete runs gave identical prepared observations, score tables, simulation tables and supplementary results. The comparison with the standalone package uses its own command and recompiled native routine. It checks the observation and map digests, counts, 70 role assessments, leading sets and scores in all three views. The old transversion subset is specific to the historical implementation.

## Sample and marker choices

The [burial and assay ledger](outputs/people.tsv) records the public dates, release status, damage, contamination fields and quality decisions. The three relatives have 1240k capture records. The boy I14853, mother I14850 and girl I14898 enter the model in that order as A, B and C. The search retains the original broad birth bounds from the [family evidence](../../network_registry/family/outputs/pedigrees.jsonl), with burial by 1349 and possible ages from 0 to 100 years. The more specific age estimates in the ledger supply context. The two recorded maternal directions constrain the comparison. The sibling label and any measured link between the children are hidden from the search.

Of 33 Erfurt individuals, the primary reference set excludes the trio, the quality exclusion I14900 and I13869, whose father I14904 has higher coverage. The remaining 28 include 21 people with 1240k capture alone, four with a combined capture assay and three with shotgun data. The restricted set uses the first 21. The reference counts estimate allele frequencies in each set. Background kinship and differences among Erfurt groups remain possible.

The 1,145,078 autosomal markers have verified chromosome, base position, genetic distance and transversion arrays. Exclude positions 25–35 megabases on chromosome 6 and 7–13 megabases on chromosome 8, inclusive. Decode each observed single allele to 0 or 1 and missing to 2. Require at least two of the three people observed, at least 14 references called and at least two observations of each allele among them. The wider and restricted inputs have 75,672 and 4,189 eligible positions respectively. Both inputs retain their original order before spacing. The all-marker and revised transversion selections restart on each chromosome. The legacy procedure takes the transversions that survived all-marker spacing.

## Scores and calibration

The [model table](outputs/models.tsv) identifies `parent_siblings` as the mother and two full siblings. In `branches_1_1` she is their only shared parent. The [scores](outputs/scores.tsv) are natural log likelihood ratios relative to unrelated people under the same marker and observation choices. Subtracting one score from another cancels that baseline. Scores within 0.00001 of the maximum share first rank. The comparison retains both histories at an absolute difference of at most two units.

The hidden Markov model integrates the unobserved chromosome choices and missing calls, counting each marker once. For each position it integrates the allele frequency with a beta distribution whose parameters are the outside counts plus one half. The assumed allele error rate is 0.005. Transmission switches use genetic distance with a Poisson crossover process and reset on each autosome. The direct comparison masks the mother. The disjoint comparison keeps positions with the mother present, alternating which child is masked at positions with all three observed. The joint comparison uses every available call. For each chromosome, its contribution plus the fit omitting it must reproduce the joint difference to within 0.000001 log units.

A separate gene-drop simulation generates founder DNA, recombination, sampled alleles and error at the union of the three marker sets. It reapplies the observed call masks and fits both histories to the same simulated family across selections. Each reference set has 256 families per history. The first half-sibling seed is 190000 for the primary comparison and 200000 for the restricted comparison. Full-sibling seeds start 1000 higher. The [primary](outputs/trials.tsv) and [restricted](outputs/capture_trials.tsv) ledgers store signed differences for every draw.

The [fixed-position test](outputs/fixed.tsv) follows inspection of the primary comparison. It first substitutes the restricted map under the wider counts, then substitutes the restricted counts. It checks that each restricted site has identical coordinates, distances, marker type, calls and missingness in both archives. The two contributions describe this order of substitution. The smaller set cannot supply adequate reference counts at every position from the wider set.
