# Follow-up checks on the reconstructed marker sequence

These checks follow the [registered analysis](DESIGN.md). Its candidate
has 257 fixed bases, 12 open sites and six disagreements between the
estimated modern phase and a historical constraint. All six lie near
the low-coordinate end. Simulated recovery was 0 of 150 for chromosome 6
and 2 of 150 for chromosome 4. Keep the original interval and thresholds.

* Separate the two historical people at the six sites. Compare the
  predicted base with each historical genotype and each available single
  observation. Count the checks in the first 250,000 base pairs and the
  remainder using the earlier study's block size. This is a description
  after inspecting the results. It cannot locate a biological boundary.
* At all 12 open markers report whether the previously nominated Erfurt
  person has a high-confidence homozygote that agrees or disagrees with
  the proposed base. Distinguish the earlier overlap. Keep this comparison
  outside the reconstruction. Use the same person to check whether the
  two pair templates agree with their genotype over that overlap.
* Compare the actual two modern copy choices in every run with the
  four-person constraints, including the modern homozygotes. Assess the
  other available genotypes at sites with only partial coverage. Check
  whether combining separate pair templates would mask contradictions.
* Repeat the orientation and recovery checks with the original, accurately
  labelled donor copies. Apply the missing data masks and reverse some
  copy labels. Compare rotated partners as before. This tests the counting
  procedure and distinguishes its failures from losses in phasing. It
  cannot change the measured performance with Beagle.
