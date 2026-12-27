# Can we date the possible Tell Masaikh and Tàrrega chromosome 6 copy?

The [six disagreements](../chr6_disagreements/README.md) known at 1f100b0
could have excluded reference chromosomes that match the rest of the
[reconstruction](../chr6_reconstruction/README.md). This follow-up tests
that possibility and the time resolution of a single measured length.
Only R3359.SG from Tell Masaikh, ROQ4 from Tàrrega and the public Bray
participants B0418 and B0462 define the four-person sequence. Reuse the
[assay and date review](../chr6_reconstruction/outputs/samples.tsv).
Both historical genotypes are imputed. Keep the transversion and direct
observation checks separate. The 1240k capture from Erfurt (I13865.AG)
carries a damage warning. Its shorter overlap defines a sensitivity
interval only. Do not count it as another independent length.

## Carrier search fixed before examining new scores

Use GRCh37 chromosome 6. Retain the original interval from 100,289,626
through 106,369,045 and **start the primary comparison at 100,403,515**,
just past the last disagreement. Also omit the first 250,000 bases or
restrict to the previously reported Erfurt overlap (102,609,098 through
106,350,725). These are nested comparisons chosen with knowledge of this
locus. They do not locate breakpoints.

1. Repeat the [earlier survey](../../historical_network/22_levant_medieval_jewish_geva/README.md)
   using its historical consensus and the original reference subsets.
   Verify the published full-interval counts. Separately use the alleles
   forced by all four genotypes and those forced by the historical pair
   alone, with a transversion-only check on each. Use the current toolkit
   consensus rules. Keep unresolved bases out of the mismatch counts.
2. Search all 2,504 people in 1000 Genomes Phase 3 and the phased HGDP
   whole genomes. Report the earlier 503 and 237 subsets separately.
   Require reciprocal coordinate conversion for HGDP, compatible alleles,
   complete phased calls and at least 90% of specified sites represented
   for the four-person test. Report losses and count zero or one
   incompatible homozygote in each person. Also score each phased
   chromosome directly. Verify exact recovery of reference copies used
   as positive controls and rejection with two planted differences.
   A diploid match can combine two different copies.
3. Test whether at least two different reference people in a panel
   carry a phased copy with at most one difference on the primary
   four-person template. Check those copies against the denser historical
   markers and count additional differences. A mutation marking this
   long copy must be derived, occur on two such copies in different
   people, have frequency at most 1% in that panel, occur on matching
   copies in at least 80% of its occurrences and have direct support in
   both burials. Check the available raw alleles and the modern calls.
   Only then run GEVA as a candidate marker of this branch. Neither
   genotypic compatibility nor a short string at the disputed end
   qualifies by itself. No new segment calling or phasing.

## Mutation ages inside the interval

Follow the [earlier separate-panel GEVA experiment](../../jewish_founder_populations/07_dating_shared_copies/METHODS.md)
even if the long-copy test fails. Use the 200-person European panel of
the Levant survey (50 each from TSI, IBS, CEU and GBR, sorted by ID
within group) with two million bases of padding on either side. Require
an unambiguous 1000 Genomes ancestral allele equal to REF, the specified
ALT base on the primary four-person sequence and the estimated modern
copy, and 4 to 39 copies in the panel. Rank by increasing derived count
in all 5,008 chromosomes, then position. Take the first eligible site
overall, the first transversion and the first with matching observations
from both burials. Collapse duplicates and retain empty categories.
Record whether any selected site also meets the long-copy test.

Use the survey's seeded GEVA build, genetic map, mutation rate of
1.25 × 10⁻⁸ per base per generation and effective population sizes of
5,000, 10,000 and 20,000. Report joint filtered medians at 10,000 with
unfiltered and separate clocks and sensitivity to population size.
Require exact repeats at 10,000 and replay the survey's three msprime
controls against their known ages. Record any errors outside a factor
of two. These controls test operation and illustrate uncertainty.
A mutation predating the older burial could have passed through a much
more recent common ancestor. A younger estimate would call its
attribution or timing into question.

## How much can one length resolve?

Recover the published Gamma results including the 4 cM truncation and
test the consequences of the actual single-carrier selection rule.
The genome scan accepted segments at 4 centimorgans (cM). A cluster
with only one qualifying medieval person here needed 5 cM for expansion.
Use the measured R3359.SG–ROQ4 length, 5.993 cM. Model a randomly
encountered tract with an exponential length and the alternative of a
tract through a specified locus with a shape-two Gamma length. Use
the standard Poisson crossover assumptions in the [length comparison](../../jewish_founder_populations/07_dating_shared_copies/METHODS.md)
and the survey. Compare no cutoff, 4 and 5 cM. The primary case is
a tract exceeding 5 cM. Later selection on marker quality, other
people and the modern screen remains unmodeled.

Use 741 CE for the Syrian sample as in the original survey, bracketed by
680 and 827 CE. Use July 1348 for Tàrrega. Compare 28 years per generation
with 25 and 30. As sensitivity checks shorten the measured span by each
of the first two excluded prefixes using genetic map distances, and
perturb the full length by ±0.5 cM. These are hypothetical measurements.
The original two-person endpoints need not change when four-person
sharing starts later.

Restrict the common ancestor to the time of the earlier individual or
before. Give conditional likelihoods at 1000 BCE, 500 BCE, 1 CE, 300 CE
and 600 CE, relative to each model's own maximum. Compare the annual
location of the maximum and equal-tail 95% sets by inversion of the
conditional length distribution. Use astronomical year numbers in
calculations (year 0 is 1 BCE). Check the formulae with simulated
crossover lengths of known ages. Require a consistent preference of
at least tenfold over alternatives and exclusion of other tested dates
from the 95% set under both selection thresholds and both sampling
models before discussing a preferred period. These assumptions cannot
establish uninterrupted descent, the source population, a migration
date or a direction of travel.

## HGDP coverage clarification before repeating the failed check

The first implementation removed a position from all 929 people if any
person lacked a phased genotype. This left only 454 of 2,791 positions
on the combined marker grid and failed the coverage check before
reporting HGDP carrier counts. The release includes missing diploid calls.
The GRCh38 header, reciprocal mapping and marker identities were checked.
At this point the 1000 Genomes marker selection was already known.

Retain the strict complete-subset filter, including its polymorphism rule,
to reproduce the survey's HGDP comparison. Record how many four-person
positions are complete across each whole panel, even when this fails 90%.
For the expanded comparison, require a complete phased genotype at
each position actually compared in each person. Missing calls count
toward neither agreement nor disagreement. Keep the original 90%
minimum on the **full number of specified positions for that person**.
Apply it to all expanded templates and report both denominators,
including excluded people. Use complete observed sites for planted
controls. Do not infer missing alleles. Preserve the original threshold
of at most one mismatch. This change affects no complete genotype.
