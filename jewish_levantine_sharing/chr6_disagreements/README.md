# Why six chromosome 6 markers disagree

**The discrepancy concerns which chromosome copy to follow.** At the
269 sites tested in all four people, both modern participants carry
every base that the Tell Masaikh genotype requires for a shared copy.
At the six disputed markers, they also carry the alternative base. The
Tàrrega individual has both alternatives too. The estimated modern
copies selected by the [original reconstruction](../chr6_reconstruction/README.md)
carry the second pattern at all six positions.

Two explanations fit particularly well. The selected copy may extend farther
toward the low-coordinate end in Tàrrega and the modern pair than in
Tell Masaikh. Alternatively, the phasing program may have joined the
wrong local stretch to the rest of the chromosome in **both** modern
people. We give the shorter overlap priority as a working explanation.
It preserves the original assignments of the modern copies, and the
mismatch with Tell Masaikh continues farther to the left.
The genotypes alone cannot distinguish the two explanations.

## A direct test of changing copies

R3359 was buried at Tell Masaikh in Syria in 680–827 CE and ROQ4 in
Tàrrega in July 1348. The modern participants B0418 and B0462 come from
the Bray Ashkenazi sample. We kept their [three separate Beagle runs](../chr6_reconstruction/outputs/phasing.tsv)
and chose the closest pair of copies again using only 185 original
markers beyond the first 250,000 base pairs. All three runs selected
the same pair as before.

We then varied which copies to compare from the start of the interval
at 100,289,626 through the last disagreement at 100,403,514. The two
modern people have identical genotypes at all 30 positions tested there.
They each have both alleles at 13 of the 30 positions. Thirteen positions
also have qualifying historical genotypes. These are different sets of
13 positions. Only the six disputed sites belong to both sets.

| What changes in the first 30 markers? | Differences between modern copies there | Conflicts where all four are tested across the interval |
|---|---:|---:|
| Keep both selected copies | 0 of 30 | 6 of 269 |
| Use B0418's other copy | 13 of 30 | 6 of 269 |
| Use B0462's other copy | 13 of 30 | 6 of 269 |
| Use both other copies | 0 of 30 | 0 of 269 |
| Keep both and allow the Tell Masaikh match to begin later | 0 of 30 | 0 of 256 |

In the last row, the Tàrrega genotype still fits at all 13 early sites.
That model makes no prediction for Tell Masaikh there. The joint
reassignment in the preceding row fits all four by changing how the
first part attaches to the rest. Both are demonstrations of compatibility
after seeing the discrepancies. Neither validates a specific historical
event. The [wider modern comparison](outputs/models.tsv) retains one or
two differences among 1,012 sites in every run under either model.

![Agreement for each copy pair and the observed Tell Masaikh bases](figures/copy_choices.png)

### What the surrounding markers add

The modern genotypes are identical for [52 consecutive array positions](outputs/identical.tsv),
from 100,251,198 through 100,439,958, including 19 where both people
carry both alleles. Either pair of copies matches between the modern
people throughout these 52 positions. The six red crosses in the middle
row show where the originally selected pair disagrees with Tell Masaikh.
The other pair disagrees with both historical genotypes once, at
100,257,066, **outside the original interval**.

The alternative pair first disagrees between the modern people at
100,457,411. Moving back to the original pair after 100,403,514 and
before 100,457,411 therefore gives an exact fit at all 269 jointly
tested markers. Extending the alternative assignment
through the whole first 250,000 bases would introduce five modern
differences. These [bounds on the choice of copies](outputs/limits.tsv)
do not locate a recombination.

Across the [preceding megabase](outputs/flanks.tsv), the original
modern pair agrees at 245 of 245 sites. The Tàrrega genotype permits
that base at 82 of 82 testable sites. Tell Masaikh excludes it at
11 of 77. On the other side of the six disagreements, all 256
four-person sites permit the original choice. That asymmetry is the
main reason to consider a shorter overlap in Tell Masaikh. All positions
use genome build GRCh37. Left and right refer to genomic coordinates.

## What the Tell Masaikh reads establish

In order of position the six bases required by the Tell Masaikh
genotypes are **CTTAGA**. The selected modern pattern is **TGCGAG**.
These letters represent six separated markers over 111,152 base pairs.

The original ancient marker table supplied one direct observation at
the six positions. Reopening the [public sequencing run](https://www.ebi.ac.uk/ena/browser/view/ERR9856820)
found [four positions with a usable read](outputs/six.tsv). All four
read bases agree with the Tell Masaikh estimate, including a transversion.
They remain after removing seven bases from both ends of each read.
The other two positions have no qualifying read. A single read can
identify an allele but cannot establish that both copies carry it.

Before inspecting the reads, we used 1000 Genomes to choose 54 additional
variants that distinguish the two patterns. With strict trimming,
**22 reads at 18 positions favor the Tell Masaikh pattern. None favors
the other pattern.** Six reads at five transversions give the same result.
[These counts](outputs/support.tsv) come from the same library used for
imputation. They provide a direct check on sequence content within the
sample. They cannot show how either modern person's chromosomes are
arranged.

In [11 imputation runs](outputs/imputation_checks.tsv) the most likely
Tell Masaikh genotype at all six sites stayed the same. Hiding just
those sites still left five or six above the 99% confidence threshold,
depending on the seed. Hiding the entire stretch reduced that count to
one in all three trials. Neighboring variants carry much of the evidence.
At other positions, the stricter filter changed one of 12 additional
informative calls in the same imputation region. The six-site stability
does not extend to every call.

## What can and cannot explain the pattern

* **A switch in only one modern person fails.** A change in the order
  of Tell Masaikh's two imputed copies also leaves a homozygous genotype
  unchanged. A change in the local assignments of both modern people
  works. The same genotype pattern can arise when both people carry
  two locally matching stretches, even if their wider relationships
  differ. The observations cannot establish shared descent on both copies.
* **An end to the four-person overlap works.** Recombination somewhere
  in the histories of these chromosomes could produce that outcome.
  So could a change in which local copies happen to resemble one another.
  No individual, date, direction of inheritance or particular meiosis
  follows from this comparison.
* **A single substitution cannot directly change six separated bases.**
  Only three of the six required changes from the selected modern pattern
  have the [usual directions of cytosine damage](https://www.eva.mpg.de/documents/NatlAcadSciences/Briggs_Patterns_PNAS_2007_1554768.pdf#page=3).
  One is a transversion. An error affecting several imputed calls
  indirectly remains possible. The mask tests and other reads weaken
  the explanation that damage at the six sites produced the whole pattern.
* **One short gene conversion cannot span these sites.** A single tract
  covering them would have to include at least 111,152 bases. A
  [human sperm study](https://www.nature.com/articles/s41586-026-10901-0)
  estimated means of 31 and 1,220 bases for its two tract components.
  Those means describe a scale, without imposing a hard upper limit.
* **Six independent errors are a poor model for this comparison.**
  All six occur at the first six of 35 positions where the historical
  genotypes decide between two modern possibilities. Only 14 of the 35
  offer the specific contrast of Tell Masaikh alone fixing a base. The
  six are also the first six of those 14. The [linked marker patterns](outputs/patterns.tsv)
  show why neither count should be treated as independent trials.
  A systematic reference or sample error remains possible.

The [methods, controls and reproduction instructions](METHODS.md)
describe the evidence behind these distinctions. The original
[257 conditional bases](../chr6_reconstruction/outputs/sequence.tsv)
remain unchanged.
