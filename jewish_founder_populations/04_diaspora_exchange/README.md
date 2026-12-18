# Italian, Bulgarian and Turkish Jewish connections to Ashkenaz

The Bulgarian and Italian samples share similar amounts of DNA per pair with the Erfurt core. **Their largest difference lies in sharing with the eastern Erfurt group**, where the Bulgarian sample averages 3.21 centimorgans (cM) per pair and the Italian sample 1.27 cM. The western and eastern contrast among living Ashkenazim is smaller. These samples leave the proposed difference in historical connections open.

![Mean sharing in living people and in comparisons with Erfurt](figures/comparison.png)

| Jewish sample | Western Ashkenazi | Eastern Ashkenazi | Erfurt core | Erfurt eastern |
|---|---:|---:|---:|---:|
| Italy, 10 people | 3.77 | 2.37 | 4.65 | 1.27 |
| Bulgaria, 8 people | 3.05 | 2.26 | 5.00 | 3.21 |
| Turkey, 10 people | 1.22 | 0.88 | 1.36 | 0.58 |

Values are mean cM per pair in segments at least 8 cM long, with unmatched pairs included. The search reproduced 56 accepted Italian and 18 Turkish matches with living Ashkenazim and found 37 Bulgarian matches. The eight Bulgarian participants have geographic assignments in the [public sample record](../../medieval_jewish_diaspora/04_sepharad_segments/outputs/labels.tsv). The ninth European Sephardic participant has an unresolved location and was excluded.

## Strength of the comparison

For each row we divided the difference between the first two means by their sum, then did the same for the two Erfurt means. This separates the balance of sharing from its total. The Italian minus Bulgarian difference in balance was 0.078 among living people and 0.353 for Erfurt. Across [all 43,758 assignments](outputs/tests.tsv) of ten and eight people the one-sided tails were 0.357 and 0.068. The [registered criterion](DESIGN.md) required both to be at most 0.025.

Restricting Erfurt to ten core and six eastern people with a single capture assay and no recorded first-degree relative in the sample increased the difference to 0.573 (p = 0.022). In that subset the Italian group had only three eastern matches. At 12 cM the tail rose to 0.278. The living comparison changed sign under two [individual omissions](outputs/omissions.tsv) and under the alternative frequency model at 12 cM. At that length 176 assignments gave an empty denominator for one focal group in each modern model. Their tests use the 43,582 defined assignments. A Turkish omission with no matches is marked as unavailable.

At additional observed transversions the Italian and Bulgarian partners agreed with the Erfurt alleles 7.98–9.22 percentage points more often than other members of their respective panels in the four primary comparisons. These [checks](outputs/agreement.tsv) support the aggregate matches. The apparent difference in their distribution needs independent Bulgarian and Italian samples. The sharing totals leave both migration direction and chronology open.

## Reproduction

The [public inputs](outputs/inputs.tsv) include the [medieval quality record](../02_medieval_networks/outputs/roster.tsv) and [observed-marker measurements](../02_medieval_networks/outputs/medieval.tsv). Run `python3 scan.py` on the staged public arrays after the medieval measurements, then `python3 analyze.py` for [mean sharing](outputs/sharing.tsv), sensitivity tests and the figure. Run `python3 verify.py` for archived call comparisons, marker filters, exact allocations and omissions.
