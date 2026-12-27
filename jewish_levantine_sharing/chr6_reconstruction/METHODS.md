# Reconstructing and checking the marker sequence

The [design](DESIGN.md) fixes the people, intervals, tests and interpretation
before reconstruction. [Additional checks](CHECKS.md) examine the pattern
of disagreements and the low recovery rate in simulations. The people and
both marker sets came from the [earlier study](../METHODS.md). Their
selection precludes a new discovery test with these data.

## Public inputs and orientation

The [input register](outputs/inputs.tsv) records the source and SHA-256
digest of each input, including the earlier study's own source register.
The [sample records](outputs/samples.tsv) retain public identifiers,
dates, assay, genome build, quality measures and warnings. The historical
comparison uses the existing shotgun calls for R3359.SG and damage-masked
Norwich SB676.SG, the Tàrrega whole-genome calls for ROQ4 and ROQ2,
and 1240k capture for the Erfurt comparison I13865.AG. Damage and
mitochondrial contamination estimates are unavailable for R3359.SG
and SB676.SG in that register. The transversion comparisons limit some
damage effects. We made no new imputation of ancient DNA.

The retained [Bray array](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636)
contains 467 people. The original markers use the [Allen Ancient DNA
Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) map called 2M in the
parent study. We matched array variant identifiers to that map and
converted dosage to the count of the GRCh37 alternate allele. We checked
all 97,136 array calls on the original chromosome 6 grid and 169,988 on
chromosome 4, including missing calls. For additional markers outside 2M
we matched unique variant identifiers and allele pairs in 1000 Genomes
Phase 3 on GRCh37. We discarded ambiguous strand orientations and duplicate
positions. We checked the position, reference and alternate alleles on
the historical maps and the 1000 Genomes reference.

Each historical genotype must have a maximum probability of at least
0.99 and two valid alleles. Every accepted genotype agreed with the
[most probable dosage](outputs/historical_qc.tsv). The toolkit's
`scan_consensus.build_consensus_template` takes unphased dosages. It
returns the only possible shared allele where one or more homozygotes
agree and no homozygote opposes it. All heterozygotes leave two choices.
The four-person result requires all four genotypes. We apply the same rule
to each pair separately. The raw historical single alleles enter the
diagnostic checks only. Genotype probabilities reflect a reference-based
model and nearby sites are correlated.

## Testing the modern copies

We used [Beagle 5.5](https://doi.org/10.1016/j.ajhg.2021.08.005),
build 27Feb25.75f, and the [existing study's wrapper and fixed-copy
procedure](../../jewish_founder_populations/06_shared_copies/).
Each input contained one focal participant, 150 simulated people
and the remaining Bray background, 464 on chromosome 6 and 465 on
chromosome 4. The other focal person was absent. We excluded the
comparison participant B0324 from chromosome 6. We included 1 million
base pairs on each side for phasing, interpolated the GRCh37 genetic
map and retained only originally typed genotypes in every test. The
[run records](outputs/phasing.tsv) include seeds, input and output
hashes. The wrapper checks that the two estimated alleles sum to the
observed dosage at every typed target and simulated genotype.

For each paired run the [four orientations](outputs/orientations.tsv)
give all choices of one fixed copy per person. Choose the unique minimum
mismatch count at original sites, including sites where one historical
genotype failed its probability threshold. The selected copy must agree
at 95% or more of the additional sites and improve on each single swap
there, both overall and among transversions. Require this in every run.
The additional markers contributed to statistical phasing. Only the
choice of copies was blind to their agreement. At a site where both
modern genotypes carry both bases, a phase proposal requires the two
selected copies to agree in every run on the same base.

We sampled 450 distinct reference haplotypes per interval from 404 people
in the 1000 Genomes IBS, TSI, CEU and GBR groups. Each of 150 triples
used three different donors. A simulated pair shared the first haplotype
and carried a different second haplotype per person. Each side had its
actual participant's missing sites. Rotating the second partners by one
place produced 150 comparisons with four different donors per comparison.
A donor can recur in another comparison through their other chromosome.
The donors differ from the Bray background, and marker accuracy pools
correlated sites. These results measure sensitivity under this simulation.
They cannot give a probability that this particular copy is shared.

With statistical phase, neither interval met the required 80% recovery
of positive pairs or 95% accuracy of proposed bases at two heterozygotes.
Both had zero passes among the 150 rotated comparisons. Supplying the
original donor copies after randomly reversing their labels recovered
all 21,603 and 35,052 known double-heterozygote bases on chromosomes 6
and 4. Thus the simulated failures arose when estimating phase.

For each run we also used Genetic Kinship's `review_phase` with the
study 40 challenge configuration, alternating the phased modern person.
Its PDS layout uses that phased diploid, the other unphased modern
diploid and one directly observed ancient allele. We used allele counts
from the 2,405 non-CEU reference people. The [phase review](outputs/phase_review.tsv)
retains the event classifications, warnings and model weights for pooled
markers and transversions. On chromosome 6 the pooled weights for
continuity range from 0.589 to 0.813 and the transversion weights from
0.288 to 0.413. The top-ranked explanation need not have most of the
weight. The toolkit flags ambiguity in interpreting recombination.

## Reading the tables

The [primary sequence](outputs/sequence.tsv) has one row per jointly
tested marker in increasing GRCh37 coordinate order. The identifier
`rsid`, reference allele `ref` and alternate allele `alt` allow direct
lookup. The flag `tv` marks a transversion. A dot in `conditional_base`
leaves the site unresolved. `decides` indicates whether a homozygote
in each pair, the historical pair alone or the modern pair alone
determines that base. `both_gp999` requires both historical probabilities
to reach 0.999. The raw columns count single observations and matches to
the conditional base. `modern_phase` records the common base of the
selected modern copies across runs. `excludes_modern_phase` names a
historical person whose estimated genotype rules out that base.
`erfurt_open_check` describes only the 12 open positions. The Erfurt
comparison within the earlier interval has `erfurt_overlap` set to one.

The wider [chromosome 6](outputs/haplotype.tsv) and [chromosome 4](outputs/chr4_control.tsv)
tables include all historical and aligned array positions. In each pair
column, `?` means both people are heterozygous, `!` means conflict and
`.` means missing evidence. `modern_phase_only` is populated only for
estimated bases at double heterozygotes. `original` denotes the historical
imputation markers on 2M, `other` the sites outside 2M and `array_2M`
array sites on 2M absent from the imputation map. The last group enters
neither the orientation choice nor its test. In the [summary](outputs/summary.tsv),
`two_raw` restricts the count to direct observations in both historical
people. The raw match categories subdivide the fixed four-person bases
with both direct observations available.

## Reproduction

Run the following in this directory on the compute host with the parent
public inputs prepared as described in the [parent instructions](../METHODS.md).
Use the toolkit revision and input digests in the input register. The
scripts require the existing public shared-copy study, its Beagle jar,
Java, NumPy and h5py. The four concurrent Java processes each use one
thread. The full replay took 98 seconds on GEEKOM and reproduced all
16 tables byte for byte, including the hashes of the phased calls.

```sh
bash run.sh
sha256sum -c <(awk -F '\t' 'NR>1 {print $2 "  outputs/" $1}' checksums.tsv)
```

For the compact public results, the first command below uses only the
Python standard library. The optional export writes a single hypothetical
haploid sample to `work/chr6_conditional.vcf`. Its filters distinguish
conditional and unresolved sites. It contains no phase-only calls. The
second verification reads back the coordinates and alleles with bcftools.
Matplotlib produces the figure.

```sh
python3 -B verify.py
python3 -B export.py
python3 -B verify.py --vcf
python3 -B figure.py
```
