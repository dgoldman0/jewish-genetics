# Sensitivity to the origins and locations of the control windows

The registered comparison placed both leads ahead of all 16 and 26 respective nonoverlapping control windows in the two executions. That result prompted a further descriptive check. This document fixes the check before scoring the additional windows. The earlier [design](DESIGN.md), the two leads and their decisions remain fixed.

A favorable placement of the original comparison windows could make the observed agreement look unusually strong. The DNA near the original match could also resemble the two leads more than DNA elsewhere on the chromosome. We will move **only the controls**. For each width, take every possible start on the quarter-centimorgan grid used in the earlier [sliding comparison](../09_marmara_chr18/SLIDING.md). Retain windows contained entirely in a single one of these areas.

* The mapped exterior below 38.5 centimorgans (cM) or from 70 cM onward tests sensitivity to the original window origins.
* The two reserved flanks, 38.5–49 and 59.5–70 cM, show the extent of agreement in the immediate surroundings. These flanks could contain related sequence. Treat them separately from exterior controls.

For each interval retain the original depth and panel-distance strata, both-read minimum of two per person, quality and fragment choices, and both kinds of difference. Use the exterior as the reference and subtract a control's own sites if it lies in the exterior. Count windows with the same or lower excess difference relative to that reference. Also report their joint count across all differences and transversions for each read selection. Record any missing strata or unscorable windows. Require exact recovery of the original control comparisons to the published precision. Repeat both executions.

The overlapping windows measure sensitivity to placement. Counts of starts give neither a number of independent comparisons nor a significance level. This check leaves the boundaries, interpretation thresholds and network unchanged.
