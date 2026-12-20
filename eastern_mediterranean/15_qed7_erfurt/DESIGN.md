# How informative was the chromosome 3 search for QED-7 and I14741?

## What was known before this check

The [single-person search](../../modern_placement/08_single_seed/outputs/review.tsv) retained two overlapping 12 centimorgan (cM) windows for the same two women. The [regional search](../04_erfurt_connections/outputs/backward.tsv) recovered neither window. Its read follow-ups addressed other pairs. The 2,042-person survey measured this pair genome-wide. Its broader marker panel includes the extra positions proposed below. The genomes have also entered other searches.

An audit of missing data and marker eligibility found 626 original historical observations in the intersection, 173 in the later mixed-reference scan and 148 jointly called positions outside the original 1,145,078-site grid. The two screens share 84 of the 173 positions. This plan precedes simulation and inspection of agreement at the additional sites. Previous results, missingness and the choice of pair are known.

## Hypotheses and observations

The primary question concerns one shared ancestral copy throughout 61–69 cM on chromosome 3, the intersection fixed by the proposals. Compare this with population background and examine 57–69 and 61–73 cM separately as sensitivity checks. Each span includes its left endpoint and excludes its right endpoint. The three tests reuse observations. A shorter segment, shared population ancestry, chance selection and technical effects can all yield partial agreement.

Use public GRCh37 calls for I14741.AG.TW and QED-7.SG. Keep the published and archive dates separate. Check the original library, contamination, damage and eligibility records, including the missing archive estimates for QED-7. Retain the mixed capture and shotgun pairing. Recover the original counts after excluding both modern arrays. Count the distinct starting observations, the people reused across them and the historical comparison pool including its focal member.

## Detection conditional on the available markers

Reconstruct the [regional short scan](../04_erfurt_connections/SHORT.md) with its pinned single-allele model, family exclusions, 0.02 cM spacing, half-centimorgan bins, cost of 10 and minimum 8 cM call. Check all three genome-wide marker totals and reproduce the absence of calls. Keep the mixed reference primary. Repeat on transversions with that reference and with the original Levantine reference on all eligible sites.

For each span and analysis simulate 8,192 replicates each with zero and one shared copy, using the archived frequency model at the actual retained positions. Draw the underlying site frequency from the reference posterior and sample one random allele per person from the simulated diploid pair. Preserve all observed flanks. Reapply the original scan and count a recovery when a single qualifying call covers at least half of the inserted span. Report any and complete overlap too. Also compare the summed log likelihood ratio at the fixed location with the simulated distributions. Use separate deterministic streams for each condition.

These are model-based recovery probabilities conditional on missingness. They omit the initial selection event, population structure beyond the reference, correlations between sites, read errors and any additional uncertainty about whether the assayed allele is authentic. The results describe the short scan alone. They give neither a posterior probability of relationship nor power for a genome-wide kinship screen.

## Additional transversions

Take all jointly observed autosomal positions on the expanded [survey grid](../../diaspora_survey/outputs/alignment.tsv) absent by physical position from the discovery grid. Verify allele classes and alignment to the original calls. Use the same two reference panels, family exclusions, marker rules and spacing. Compare the summed likelihood on these extra sites at the fixed spans without requiring that the scanner discover their endpoints. For each condition report the simulated background 95th percentile, the fraction of one-copy trials above it, and the observed rank under each model. Score both zero and one-copy controls at the same positions. Compare the core score per marker with the same pair in complete nonoverlapping 8 cM windows from 0 cM on every other autosome with at least as many eligible extra positions as the core, keeping the usual chromosome 6 and 8 exclusions. This comparison describes variation in the pair's own background.

For a supportive additional-marker result require the primary core to exceed its simulated background 95th percentile, positive evidence under both references and a score above the 95th percentile of the other windows under the mixed reference. Interpret a low score against a full copy in light of recovery and its rank under the one-copy model. Report failures and unavailable controls. Marker separation affords a check on selection at the original sites. Linkage, shared libraries and prior genome-wide use limit independence. Leave both proposals pending independent evidence. The result alone cannot assign a pedigree, a community identity or a migration route.
