# Checks after the initial chromosome 6 search

The [registered comparisons](DESIGN.md) found no genotype conflicts
between the first four people and B0047 and B0168 at 251 jointly tested
sites in their intersection. B0458 also allowed the estimated modern
copy throughout a shorter window. B0258 first excluded it at position
105,412,932. The first three profiles in both historical rankings were
I13865.AG, CGG_2_107508.SG and I2143.AG. None passed continuity.
The following checks describe those results after selection. They
cannot supply a new independent discovery or date.

* Inspect the six disputed sites and the twelve open positions in the
  four new modern people. Include the sites outside their nominated
  windows with an explicit flag. Check the complete original segment
  before trimming. Report boundaries imposed by opposing genotypes
  across the available flanks. Keep the different windows visible.
* Count people compatible with all three estimates of the original
  shared modern copy among all 467 Bray profiles on the full and
  primary intervals. Require at least 90% coverage of the sites with
  an estimated shared allele in each run. Compare the number of
  disagreements on the original grid and the separate withheld grid.
  The original 467 include the two defining people. Most other people
  were also present in the phasing background.
* Use the toolkit's existing phase review with each original modern
  person phased, the two new modern partners unphased and a single
  observed allele from a historical person. Retain both nominated
  intersections. Repeat for the Erfurt comparison with the original
  modern pair in the two three-person overlaps. Check the first
  three historical profiles against the original modern pair in
  the primary interval. Review coverage and both marker classes.
  A favorable ranking for one group cannot phase all the people
  together.
* Check the 15 additional historical positions aligned by the scanner
  against the prior reconstruction. They were outside its original
  marker grid. Repeat the primary search limited to that grid.
  For the calibration, separate the mismatch, subinterval and
  transversion requirements that prevented full recovery.

## Dependence on the modern comparison panel

The selected profile B0047 has one heterozygous genotype in 1,040
calls across the original interval. The genotype specifies the original
modern estimate at the 12 open sites and all six disputed positions.
B0047 was in the background of both phasing runs. Test this dependence
before interpreting the agreement.

1. Check the ordered public chip genotypes against both original
   phasing inputs. Count heterozygous sites in B0047 inside and on
   both sides of the interval. Compare the two original modern people
   and other selected profiles directly against B0047. Record missing
   and heterozygous positions explicitly. This check cannot establish
   what caused the low heterozygosity.
2. Repeat the original Beagle procedure, including the original
   controls, without B0047. Then remove every background person
   compatible after the 250 kb trim as well as B0258. In both cases
   keep the original two people separated, preserve the original
   sample labels, marker order, seeds and map, and disable imputation.
   Use the original orientation rule. Report differences at the 12
   open and six disputed sites, withheld discordance and failure of
   the original control thresholds. Treat differences between runs
   as sensitivity to the changed panel, including stochastic effects
   of changing the sample count.
