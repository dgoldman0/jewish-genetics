# Does the medieval network improve a modern participant’s placement?

## Registration

This is an internal prediction experiment using previously studied public
data. The panel summaries, several overlaps and the medieval kinship results
are already known. This design precedes fitting or scoring the new models.
Freeze the tables from revision `d90b2c6852489bd0e8105315a9b30b5f3c573435`
and the public sample index by SHA-256 in [the input register](outputs/inputs.tsv).
Later discoveries enter a new comparison with a new register.

The question concerns a modern person with a known reference panel. Given
that another candidate segment was detected, which medieval person does it
involve? If the structure among the medieval people matters beyond panel
frequencies and medieval group membership, a network model should predict
that person more accurately on other chromosomes. Common founder sharing,
different detection rates, close relatives and chance may explain the
observations equally well. The benchmark can distinguish predictive value
on these calls. It cannot distinguish a direct ancestor from a relative
of an ancestral population, identify a migration, or determine identity.

## People and evidence

* Keep all 325 public Behar panel participants in the denominators, with 148
  people in 13 Jewish panels as the primary series and 177 people in eight
  comparison panels scored separately. Retain the source target groups,
  including the pooled Balkan group. Use the public row index to link the
  826 reported modern–medieval calls of at least 8 centimorgans (cM). Check
  counts against every medieval person by target group, including zeros.
* Use the seven Tàrrega and 24 Erfurt individuals with comparable searches.
  Use combined capture data for Erfurt individual I14852 once. Exclude the
  duplicate 1240k-only row. Preserve the five published analysis strata of
  the pair table, including I14852 as a singleton. Keep individual dates
  and burial sites separate from genetic group labels. Retain only passing
  source records with recorded damage and contamination checks, reconcile
  assay and GRCh37 coordinates, and retain release warnings.
* Calculate observed counts, distinct chromosomes, and cM per possible
  comparison by person, panel, burial site and stratum. Report the additional
  directly observed marker agreement relative to the earlier study’s peers,
  including transversions separately. Preserve missing support as unknown.
  The earlier caller used target frequencies. Its Ashkenazi frequency
  correlation fell below 0.96 and two European control segments reached
  12 cM. These calls remain exploratory even if prediction improves.

## Prediction rule

Train on odd autosomes and score on even autosomes. Repeat with the two
sets exchanged as a stability check. A single event is a distinct modern
person, medieval person and chromosome with at least one qualifying call.
Fit the following distributions separately within each series. Each fit
uses only the training chromosomes, including the medieval graph.

1. Count each medieval recipient’s events among all other participants in
   the series. Add half an event per recipient and normalize to give a
   pooled distribution. Smooth the counts from other participants in the
   same modern panel with ten events from that distribution and normalize
   to obtain the panel prediction q. This partially adjusts for differences
   in detection and common sharing.
2. For each training match to medieval person j, give a distribution over
   recipients k proportional to q(k) with twice the weight within j’s
   stratum, including j. Mix these distributions, one per training event,
   with four copies of q and normalize. This is the group model.
3. For the network model use the same rule and multiply each weight before
   row normalization by 1 + min(C(j,k) / 40, 1). C is the sum in cM of
   autosomal phased ancIBD segments of at least 8 cM between j and k, on
   training chromosomes only. Set the diagonal to zero. The cap limits
   any one relationship to a doubling, even for first-degree relatives.
   Use uniform ascertainment across all 465 pairs. The refined unphased
   tract list covers selected pairs and enters the overlap analysis only.

The constants are fixed modeling choices. With no training matches both
individual models return q. Report the negative base-two log probability
of the withheld recipient, averaged first over events for each person,
then equally over people with a withheld event. Report both the total and
the number with events on both sides. People without a withheld event
supply no conditional score. This test measures placement conditional on
detection and leaves the probability of detection open.

## Checks and interpretation

Measure gain in bits per person’s average prediction by subtracting network
loss from group loss. Also compare against the panel model and report pooled
loss. Shuffle graph vertex identities within each medieval stratum, keeping
the whole weighted topology, groups, event counts and all baselines fixed.
Use 999 shuffles per direction and series, with the one-sided tail
(1 + number of gains at least as large as observed) / 1000. Use a separate
2,000-draw paired bootstrap of scored people within each modern panel,
holding fits fixed, for a descriptive 95% interval on the group comparison.
Use NumPy PCG64 with seeds 3401 and 3402 for odd and even training,
adding 100 for controls and 1000 for the bootstrap. Both splits reuse people.
Neither resampling procedure accounts for all shared ancestry or technical
dependence. The shuffle also changes which individuals have high degree.

Repeat scores in both directions with these separate changes.

* Raise the cutoff to 12 cM for both kinds of segments.
* Remove both ROQ7 and I14852 to test dependence on the cross-site pair.
* Keep one representative of each of the six pairs with at least 250 cM
  in the full unphased screen. Remove I13869, I14853, I14852, ROQ13,
  I14851 and I14903. This fixed sensitivity uses previously known kinship.
* Restrict medieval recipients and edges to Erfurt 1240k-only samples.
* Retain modern calls with positive agreement advantage at additional
  transversion markers and at least one such marker. Also report the
  restriction to calls with measurements irrespective of sign. This tests
  support for detected calls. It is not a transversion-only genome scan.

Treat the network as promising for follow-up only if it beats both panel
and group models in both directions in the Jewish series, the primary
shuffle tail is at most 0.05, and gains over the group model remain positive
in both directions after pruning relatives and requiring transversion
support. Report all results regardless of sign. This is one fixed model.
External validation would require fresh searches or participants.

## Same-location evidence

For each of the same six pairs and each modern person, intersect all three
intervals on the same chromosome using genetic and physical coordinates.
Require a common span of at least 4 cM with positive physical overlap.
Use the refined unphased intervals where archived for that pair, otherwise
the phased intervals. Count at most one overlap per person, pair and
chromosome, keeping the longest. Report co-matches and overlaps separately.
Two modern matches to relatives may reflect a single inherited segment.
Coordinates alone leave the shared copy unresolved. Never propagate a
match through a chain of different loci.
