# Reproducing the Erfurt transmission study

## Check the committed result

Run from this directory with Python 3.11 or later. The first check uses the standard library. The second also reads Git objects in this repository.

```sh
python3 -B verify.py
python3 -B verify.py --sources
```

The [verifier](verify.py) checks the [file inventory](outputs/files.tsv), both families, polarity, the transmission counts, quarter and partition sums, the original direct tests, reference substitutions, the simulation totals and the decision rules. The source option rebuilds the input inventory from revision `3ce51889d7cb7e6e53e47ddfd1eb8049c299c646`. The compact check does not require genotype files.

## Inputs and staging

The first 43 records of [inputs.tsv](outputs/inputs.tsv) cover the [original comparison](DESIGN.md). The last three cover the [post-selection diagnostics](DIAGNOSTICS.md). Stage in a fresh checkout. The source directory under ignored `work/` must be absent. Supply the public AADR v66.p1 1240k annotation file and [Waldman et al., Data S2](https://ars.els-cdn.com/content/image/1-s2.0-S0092867422013782-mmc2.xlsx) as the two paths below.

```sh
python3 -B stage.py
python3 -B publication.py "$ANNOTATION" "$SUPPLEMENT"
python3 -B verify.py --sources
```

[Publication checks](publication.py) align the published grave, age, sex, family and subgroup fields of 33 individuals with the archaeological extraction. Table 1 supplies combined radiocarbon ranges where available. The archaeological extraction also lists individual laboratory determinations from Table 3. Context dates come from the public archive. The two separate capture rows and their merged representation in [assays.tsv](outputs/assays.tsv) all identify the same person. The Twist row is marked MERGE_PASS and has the same two library identifiers as the combined row. Treat it as a sensitivity check. The merged row is the prespecified target.

The numerical run uses Linux, Python 3.11.18, NumPy 2.4.6 and h5py 3.16.0. Set `PYTHON` to the interpreter. Set `PUBLIC_CACHE` to the root containing the following public files.

- The 22 [GLIMPSE2 probability files](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) and the [packed historical genotype matrix](../../medieval_jewish_kinship/README.md) use their paths from the manifest. The [earlier imputation inventory](../../medieval_jewish_diaspora/04_sepharad_segments/outputs/inputs.tsv) supplies the chromosome hashes.
- Place the public 2M marker file under `shared_public/` and the Erfurt–Norwich 50-row archive under `shared_public/aadr_cache/`, using their manifest names. A preflight check stopped at a 63-character marker digest in the Study 14 source list. The complete 64-character digest in the earlier imputation inventory agrees with the data and the [diaspora survey](../../diaspora_survey/outputs/inputs.tsv). The Study 14 inventory supplies only the matrix digest here.
- Set `RESERVED` to the archived `reserved.npz` from [Study 6](../../historical_network/06_replay/REPRODUCE.md). A fresh reproduction can regenerate this file in an isolated checkout of the frozen revision with `python3 -B direct.py "$PUBLIC_CACHE"` from `historical_network/06_replay`. That command also regenerates the original direct screen. This study checks the archive hash and matches every relevant observation and coordinate to the public matrix.

For a separate compute machine, copy the study scripts, plans, `outputs/` and the prepared `work/refs/` together. The [input reader](sources.py) verifies the staged digests, coverage and identity records before opening the comparison. Use a fresh name for each trial. The wrapper applies idle I/O priority, CPU niceness 19 and single-threaded numerical libraries.

```sh
export PYTHON
bash run.sh trial_one "$PUBLIC_CACHE" "$RESERVED"
bash run.sh trial_two "$PUBLIC_CACHE" "$RESERVED"
"$PYTHON" -B verify.py --replay trial_one trial_two
```

Use `--prepare` for input and alignment checks only or `--families` for the two reconstructions alone. Only full runs support replay. The [summary script](summarize.py) builds the three derived tables from a fresh output directory populated with the trial tables, and refuses to overwrite existing results. The verifier recomputes those summaries in memory. On the recorded runs, all 17 numerical tables and 44 chromosome products reproduced byte for byte. [Time measurements](outputs/timing.tsv) cover loading, hashing and numerical analysis, including saving the chromosome products. They exclude interpreter startup, staging, network transport, final summary serialization and replay verification. The two low-priority runs took 5.999 and 5.759 seconds, using up to 1.66 GiB of resident memory. The measurements start with existing imputed genomes.

## How to read the reconstructed transmissions

The [product manifest](outputs/products.tsv) gives family, sampled parent, child, chromosome, file name, size, record count and SHA-256 digest. The 44 NumPy arrays occupy 31,512,178 bytes in the trial directory. For example, the following reads the two parental alleles at distinguishing sites for the boy in grave 50.

```python
import numpy as np
rows = np.load("work/trial_one/A_11.npy", allow_pickle=False)
distinct = rows[rows["state"] == 3]
labels = distinct[["bp37", "ref", "alt", "mother", "father"]]
```

Each row has GRCh37 location, genetic position in cM, reference and alternate alleles, transversion flag, child and sampled parent alternate-allele dosages, maximum genotype probabilities, indicators for direct call availability, state and the two transmitted alleles. The allele fields use 0 for reference, 1 for alternate and −1 for unresolved. State 0 means incompatible, 1 ambiguous, 2 equal transmissions and 3 distinct transmissions. [Transmission code](transmissions.py) enumerates the possible alleles, reloads the product and compares it with independent dosage rules. A sequence of inferred alleles records what one child inherited. Recombination means this can involve both chromosomes of the missing parent.

Of 695,387 [common positions](outputs/alignment.tsv), 26 had incompatible allele definitions. The imputation map extrapolated chromosome 17 base 6,689 to −0.0238 cM where the other map begins at zero. That position was excluded before scoring. For the 13 imputed individuals, [genome-wide agreement](outputs/polarity.tsv) between direct observations and high-confidence homozygotes exceeded 99.9% in every person. The comparison checks allele coding and cannot measure accuracy against independent DNA.

## Tests and limitations

[Comparison code](comparison.py) uses the maternal fraction in the reference group at each eligible site. The statistic is the woman's observed fraction minus the average of those fractions. Positive values favor maternal, negative paternal. Every site receives equal weight. The [primary table](outputs/direction.tsv) includes raw alleles and comparisons supported by at least two references. A direct allele that differs from one copy can come from the other chromosome. Only confident imputed homozygotes can exclude a proposed copy under the stated genotype assumptions. The [recount](audit.py) uses the saved family file to recompute both modes marker by marker with exact fractions for the expected totals.

The original rules give four primary signs per person across two modalities and two marker sets. Each modality adds two halves, four block deletions, eight reference omissions and two alternative probability thresholds on all markers. The [36 checks](outputs/rotations.tsv) overlap. The four additional transversion signs at the alternative thresholds are descriptive. [Substitution results](outputs/decisions.tsv) for other people and [assay and direct-only checks](diagnostics.py) were examined after the initial result. The raw contrast outside the common grid excludes all shared coordinates, including low-confidence sites. It still draws on the same underlying samples.

[Artificial copies](outputs/implants.tsv) place each inferred transmission beside either phased chromosome from each of the eight comparison individuals. Each donor is excluded from its own reference. The direct simulations draw one allele per observed position 500 times per chromosome with seed 14853. The [totals](outputs/controls.tsv) show correct direction for all 31 evaluable whole-interval imputed implants, with one paternal trial too sparse. All 16,000 direct whole-interval draws with inserted copies gave the intended sign. On transversions, 344 of 8,000 maternal draws and 34 of 8,000 paternal draws pointed the other way. The background draws also produced signs in both directions. These simulations condition on the transmissions, assume a complete copy and reuse eight donors. They test the calculation and coverage, leaving the historical false assignment rate uncalibrated.
