# Sensitivity to genotype confidence

Omitting only the nine opposing medieval genotype estimates closed the
gap. All nine Erfurt estimates had less than 95% genotype probability.
The Syrian genotype estimates at the same positions were heterozygous.
The two Syrian comparisons appeared to prefer different copies in that
person. To check these observations without selecting markers by the
alleles at the gap, filter the entire chromosome by the lowest genotype
probability among the medieval pair or all three people. Keep thresholds
0.90, 0.95, 0.99 and 0.999. Repeat ancIBD on the retained sites.
Report marker loss, all calls covering the focal position, whether both
medieval interior points are in one unmerged call and how often the two
Syrian comparisons clearly prefer opposite copies within the gap at the
original thresholds. Repeat the main orientation count and the count
of opposite medieval assignments at the first 42 sites. These checks
reuse the estimated genotypes and phase. They describe sensitivity to
filtering, with no claim that one set of endpoints is correct.

## Control for lost information

The chromosome-wide filter at 0.95 or above restored one unmerged
medieval interval. At 0.99 the two Syrian endpoints on the left almost
coincide. No positions in the first 42 passed the full orientation
threshold after filtering. Check which person's comparisons remain
informative there. Repeat the two planted join examples with the
historical three-person masks at 0.95 and 0.99 under both clean and
stress conditions. Check the appearance of continuity without merging,
including cases that split before filtering, and the left-end separation.
This checks what the loss of markers alone can do. Marker selection
in the actual data can depend on the underlying genotype and the
imputation reference, which the control does not model.
