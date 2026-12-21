# Reproducing the Erfurt grave 45 comparison

## Public inputs and order of work

The [input manifest](outputs/inputs.tsv) records accessions, byte counts, SHA-256 digests and source revisions. [Stage the inputs](stage.py) from the public research tree at `aedddbc` and Genetic Network Discovery at `cbf3c53`. The latter contains the experimental Genetic Kinship comparison for explicit pedigrees. The two large public files remain on the workstation. The genotype archive contains multiple studies. We read the Erfurt observations and the common GRCh37 map only. The [Erfurt study](https://doi.org/10.1016/j.cell.2022.11.002) and [archived burial register](../../tarrega_erfurt_kinship/06_historical_archival_cross_check/outputs/erfurt_bioarchaeology_isotopes.tsv) supply the family records, group labels and ages. The date and quality fields follow the [Allen Ancient DNA Resource, version 66.p1](https://doi.org/10.7910/DVN/FFIDCW).

The [design](DESIGN.md) was recorded in `750927a` before scoring. The training fits and predictions by history were fixed in `971d2a2` before scoring chromosomes 1, 4 and 5. [Prediction](predict.py) checks the exact file digest of the selected histories. The later [sensitivity plan](SENSITIVITY.md) in `a3877d9` followed inspection of the initial results. It addresses a second recorded relative in the reference set and the large chromosome 12 contribution. The fixed-position masking checks are diagnostic.

## Observations and possible histories

[Preparation](prepare.py) checks the two archive hashes, four marker arrays, sample identities, published age and date fields, assay, damage, mitochondrial and X contamination fields, review flags and single-allele encoding. The [four people](outputs/people.tsv) all passed the archive filters on the 1240k capture assay. Damage warnings apply to the mother and boy. The girl has observations at 117,038 capture sites, compared with 523,679 for the boy, 556,228 for their mother and 787,220 for the older woman. The transversion analysis checks sensitivity to damage and to the subset of positions available. It shares 3,836 training markers with the all-marker fit.

The boy's recorded interval is 1288–1389 CE, his sister's 1282–1389 and their mother's 1297–1395. The older woman's 1250–1400 interval comes from cemetery context. We allow each death through 1349, apply the recorded ages and allow 50–100 years for the open age category. [The pedigree definitions](models.py) impose 12–60 years per parent–child step, with births by the recorded parent's death. A difference-constraint check finds a possible calendar for all 18 histories. No date receives greater weight.

Two maternal links are given throughout. The main family has full siblings. Each of seven one-sided alternatives on either side connects the woman to this family. A two-sided alternative makes her a great-grandmother twice via two distinct children. Two additional histories leave her outside the family and give the children separate fathers, either unrelated or full brothers. More complex relationships and multiple distant routes through the community remain possible. The [history table](outputs/histories.tsv) gives each edge, the number of inheritance states and the expected additive relationship coefficients for the woman with each child, the woman with their mother, and the siblings with one another. The two-sided history increases the siblings' expected coefficient from 0.5 to 0.53125.

## Marker sets and reference groups

The [marker ledger](outputs/grids.tsv) reproduces the earlier trio selections, including both index hashes for each panel. The 28 references in that comparison excluded the three family members, I14900 on quality grounds and I13869 because her father I14904 had more observations. The present 26 exclude grave 45 and I14854. Nineteen of the 26 have 1240k capture alone. Four have combined capture and three have shotgun sequencing. The 19-person restriction leaves 886 all-marker positions and 174 transversions on the training chromosomes. At just 30 of those transversions do we observe both the girl and the woman.

Use the 1,145,078 autosomal positions with exclusions on chromosome 6 from 25 through 35 million bases and chromosome 8 from 7 through 13 million bases. Keep sites with at least two people observed in the family comparison, 14 outside observations and two outside observations of each allele. The toolkit spaces the eligible sites at least 0.05 centimorgans apart within each chromosome. The transversion selection starts with unspaced eligible transversions. Removing a reference or masking a comparison person can only reduce the set of eligible sites. We start again with the eligible unspaced grid for each restriction, then repeat spacing.

## Fitting and testing

[The four-person fit](fit.py) follows 3,956 inheritance states across the 18 histories. The exact forward recursion sums over possible transmissions along each chromosome. For each marker the toolkit integrates the allele frequency with a beta distribution using the two outside counts plus 0.5 each. It samples one of two copies per observed person with equal probability in the observation model, allows 0.5% allele error, and integrates over missing copies. Transmissions follow the map with Poisson crossing over and a fresh start on each chromosome. The likelihood assumes independent founder alleles between sites. Background haplotypes shared between families, additional relatedness, correlated errors and ancestry differences within Erfurt can affect the scores.

We subtract the full-sibling family with no recent link to the older woman from every log likelihood. The [training scores](outputs/training.tsv) retain contributions by chromosome. Ties allow 0.00001 log units. The [choices](outputs/choices.tsv) keep every history within two natural log units of the best. This margin measures separation among the tested histories. It provides neither a probability of relationship nor a date. The two different-father alternatives are important controls. On the main and transversion training maps, the model with brothers as fathers scores +0.15 and +0.07 relative to full siblings. Unrelated fathers score −8.21 and −3.34. On the three reserved chromosomes the model with brothers scores −1.89 and −0.87. The small differences between related fathers and one father leave those histories difficult to distinguish. The [earlier trio test](../19_erfurt_pedigree/README.md) compared full siblings with maternal half siblings having unrelated fathers.

[Predictions](outputs/predictions.tsv) report the fixed choices against the same reference history, including the choice within each group. The [full scores](outputs/reserved.tsv) retain all alternatives for audit. The individual windows use the exact inclusive base positions from the earlier study. We preserve spacing from the whole chromosome and restart the recursion at each window. The two chromosome 1 intervals overlap. Only whole chromosomes enter the combined comparison. The [prior chromosome 5 call](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv) spans 77,606,215–89,205,706 bases, or 88.8264–99.9117 centimorgans. Its earlier analysis and the mother's [segment summary](../../medieval_jewish_kinship/outputs/stage3a_te32_uhmm_allpairs.tsv) provide context only.

The [comparison burials](controls.py) have at least 400,000 observed sites by 1240k capture alone. For each, remove that person from the references and keep a call in the fourth column only where both that person and the woman were observed. The family can contribute sites even when the fourth column is missing. Check that both fits use the same indices. [Matched scores](outputs/matched.tsv) use the usual full-sibling reference. The [paired contrasts](outputs/controls.tsv) compare the best history on each side with the best of the three outside histories for the same target. A positive difference between these contrasts favors grave 45. The nine people include five from Erfurt-ME and four from Erfurt-EU. Distant kinship among these people is possible.

## Power and decision

[Simulation](simulate.py) draws independent founder alleles conditional on beta-distributed frequencies, then transmits entire chromosome copies with random crossovers through the specified pedigree. Each family has its own NumPy generator seeded by `[20261221, history_index, draw_index]` with both indices beginning at zero. Sample one allele per site, flip it with probability 0.005 and apply the observed call mask. Both marker sets come from this one draw at their union of positions. The pilot checks the selected positions and the likelihoods there against the full unspaced comparison. The [trial table](outputs/trials.tsv) preserves each score, rank and decision. The [summary](outputs/power.tsv) separates the best history, inclusion within the margin, unique group and agreement on group and degree. A family without a connection can stay unresolved. These simulations evaluate the two-map decision on the training chromosomes alone. They do not reproduce the original network search or estimate its false discovery rate.

[Assessment](assess.py) applies all the registered conditions to [each proposed side](outputs/assessment.tsv). The training sets must agree on one group, that group must lead in each chromosome omission and the restricted references must permit it. Require at least 24 of 32 correct joint group calls for each retained history and at most four wrong assignments in the 96 families with no connection. Each reserved score must exceed zero against the fixed full-sibling family. Each matched comparison with an Erfurt-ME peer must favor grave 45 on both marker sets. Assigning a degree also requires a single common degree and at least 24 of 32 correct joint group and degree recoveries for every retained history.

## Additional checks

The register identifies I14848 and I14854 as second-degree relatives of I14855. The registered reference group retained I14848. The [additional fit](outputs/sensitivity.tsv) keeps only I14855 from these three. With 25 references the leading maternal history scored +3.96 on all markers and −0.29 on transversions, followed by −1.35 and +0.30 on the reserved chromosomes. The counts of [matched people exceeded](outputs/sensitivity_controls.tsv) remained the same in both groups. With the 18 capture-only references just 793 positions and 158 transversions remained. The all-marker fit favored unrelated fathers with grave 45 outside the family. The transversions retained all four groups. This small reference set leaves the sibling comparison sensitive to marker selection.

In the [whole training set](outputs/masked.tsv) and [chromosome 12 checks](outputs/influence.tsv), markers retain their original spacing. Hiding the mother makes equivalent maternal and paternal histories tie. Hiding the older woman gives every one-sided history the same score as the full-sibling family without a connection. With only the two women observed on chromosome 12, the original leading maternal history scores +0.83 on all markers and −0.23 on transversions.

## Running the checks

The compact checks use only the standard library. The optional source check requires this Git history and a neighboring `genetic-network-discovery` checkout. It prepares the pinned public files in ignored storage. Run from this directory.

```sh
python3 -B verify.py
python3 -B verify.py --sources
```

For numerical reproduction use an isolated directory under the workstation's `~/jewish-genetics/` tree with the study files, the compact outputs and the staged `work/inputs/` directory. [Preparation](prepare.py) locates the existing public matrix and annotation by their manifest names. Use the same environment to reproduce the exact table bytes. The original run used Python 3.13.18, NumPy 2.5.5 and g++ 15.2.0. The runner limits numerical libraries to a single thread, lowers CPU and I/O priority and uses up to four workers for simulations. Supply fresh directory names for each run.

```sh
bash run.sh prepare.py pilot_input
bash run.sh simulate.py pilot_input pilot pilot
bash replay.sh full_check series
python3 -B assess.py
python3 -B verify.py
```

The eight-family pilot took 2.73 seconds. The full series of 576 families took 47.62 seconds. A fresh [replay](replay.sh) took about 68 seconds across all numerical steps, with peak process memory of 1.65 GiB during array preparation. All 17 workstation tables matched byte for byte, including all 1,152 simulated marker-set fits. The shorter `replay` mode checks one draw per history. The local audit checks the inputs and decision table separately. All genotype arrays and temporary files stay in ignored storage.
