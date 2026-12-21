# What the family records add to the Jewish network

A woman buried in grave 51 at Erfurt, I14898, now appears alongside her mother and brother in family searches. Previously she could start a search, yet the placement graph gave her no measured route to either relative. The other addition among the medieval burials is a comparison between ROQ7 at Tàrrega and I14736 at Erfurt for which different tests give different answers.

Together these observations bring the number of searchable pairs among the 28 medieval starting people from **69 to 72**. They increase the evidence for connections within and between the two communities. The main search still reaches the same 28 people. The [exploratory network](../../historical_network/10_network_update/README.md) reaches four additional people in earlier populations. Neither search gains a new route to the Levant.

## A family can be visible even when its segments are missing

The [archive annotations](../../diaspora_survey/outputs/controls.tsv) identify I14850 as the mother of I14853 and I14898, who are recorded as siblings. The [combined survey](../../diaspora_survey/README.md) recovered both comparisons involving the daughter in all 20 priority selections. The placement study had [kept the daughter as a query](../../historical_network/07_incremental/outputs/additions.tsv). Its missing measurements say little about the strength of this family evidence.

We [hid each documented Erfurt relationship](outputs/hidden.tsv) in turn, removing the pair's measurements as well as its family record. With measured intervals alone, one of the four pairs still had a mutual contact. With the other family records available, all four did. When the sibling record was hidden, the only intermediary was their mother. Her two relationships to the children were compatible with both full and half siblings in the supplied family models. The route supplies no continuous measured interval. This is a check that the search can use the remaining records. The relatives and their annotations were already known.

The [earlier read study](../../medieval_jewish_kinship/README.md) found fewer mismatches inside selected autosomal stretches for ROQ7 and I14736. The inside-to-outside ratios were 0.750 across markers and 0.682 on transversions. In the placement study, the 16.42-centimorgan chromosome 8 comparison failed the [first marker check](../../historical_network/06_replay/outputs/check.tsv) and passed the [second](../../historical_network/06_replay/outputs/audit.tsv). The family search carries the read evidence with that qualification. A modern interval cannot traverse this pair. The X chromosome remains a separate observation. The previously studied ROQ7 comparison with **I14852** is a different pair and retains its 16 accepted autosomal intervals.

## How much of the wider panel changed?

The [379 people](outputs/people.tsv) include the medieval starting group and 351 historical comparisons. The [evidence table](outputs/relationships.tsv) counts a pair once even when several studies found it. Of 46 relationships recorded on both sides in the Allen Ancient DNA Resource, four join Erfurt burials. The remaining 42 describe comparison families. A connection within one of those families tells us about the people buried there. It cannot by itself establish descent from, or affiliation with, a Jewish community.

| Search | Pairs with measured intervals | Pairs available to family search | People with at least one family search contact | Public modern participants with an extension |
|---|---:|---:|---:|---:|
| Main | 70 | 118 | 65 | 122 |
| Exploratory | 74 | 122 | 70 | 125 |

Of the 48 additional pairs in the main family search, 43 have an archive relationship, four have supporting segment or read evidence and one has a genome-wide lead alone. Just three additions involve the medieval starting people. The [comparison](outputs/comparison.tsv) uses undirected contacts for family searches. Placement separately requires a common physical interval and at least 4 centimorgans on the same chromosome in chronological order. All 110 main and 112 exploratory extensions reproduced with the same participants, people, coordinates and references.

The supplementary genome-wide tally overlaps those categories. **Twenty pairs passed a saved genome-wide screen. Fifteen have recurring or chromosome-omission support and three more have separate segment support, giving 18 of 20.** The underlying screens reused observations and the large survey retained only a selection of pair statistics. These counts describe [the specified sources](DESIGN.md) on this roster. They cannot estimate a success rate for the full survey.

Two leads lack that support. The comparison between Csokorgasse and Mödling (CSK025 and MGS292) remains available to the family search. For I14903 at Erfurt and I4613 at Aktaş-Mevki in Anatolia the mean dates differ by 725 years. The [earlier genome-wide score](../../historical_network/05_discovery/outputs/audits.tsv) passed, the [regional screen](../../eastern_mediterranean/04_erfurt_connections/outputs/direct/pairs.tsv) missed it and neither supplied a recurring interval. The earlier study's time flag keeps that pair in the review table pending assessment. The absence of an interval has uncertain weight at the available coverage.

## The eastern comparisons

Of [31 nominations](outputs/reviews.tsv) examined in the regional study, three already have whole-pair returns and 28 remain pending. The regional genome-wide trigger and joint interval test were both negative for every nominated comparison. The targeted read work at Sipar and Čepinski Martinci supplied no qualifying interval.

For QED-7 at Qornet ed-Deir and I14741 at Erfurt, the [six-run review](../../eastern_mediterranean/17_qed7_six_runs/README.md) adds one [common test](outputs/intersection.tsv) of two overlapping proposals. The chromosome 3 interval at 61–69 centimorgans scored +1.81 over 400 sites. The first half scored below zero and none of 24 comparison windows matched the target density. The two original windows remain open. Reusing that intersection twice would overstate the evidence. The earlier Tàrrega comparison with ROQ3 and the unreplicated chromosome 19 window with I14740 concern different pairs.

## What the new searches recover

The [search replay](search/README.md) found an indirect route for 68 of 70 hidden measured pairs using up to two intermediaries. Only three routes recovered the same stretch of DNA, all in one chromosome 10 trio. In a separate comparison with the two Qornet ed-Deir relatives, I14741 at Erfurt supplied both highest all-marker scores among 52 pairs. Neither passed the genome-wide screen. QED-7 fell to 24th on transversions.

## Using and verifying the update

Use [the main evidence](outputs/pedigrees.jsonl) or [the exploratory evidence](outputs/exploratory.jsonl) with the matching public panel. The files carry 28 broad birth ranges and 57 comparisons. Nine of those comparisons also have measured intervals in the main panel. The 912 proposals and six outstanding measurement requests stay in the source workflow. A changed panel digest requires another identity and evidence review.

From this study directory, the first command checks the saved roster projection, interval references, results and source tables with Python alone. The other commands use a local Genetic Network Discovery checkout with the [pinned panels](outputs/inputs.tsv) and the pedigree search. The search example needs a fresh output directory.

```sh
python3 -B verify.py
tool=../../../genetic-network-discovery
python3 -B verify.py --tool "$tool"
PYTHONPATH="$tool" python3 -B -m genetic_network.pedigrees \
  "$tool/applications/jewish/update/outputs/panel.jsonl" --evidence outputs/pedigrees.jsonl \
  --between I14853.AG I14898.AG --hide I14853.AG I14898.AG --out work/siblings
```

Run `python3 -B build.py --tool "$tool"` to rebuild the tables and both evidence files. The optional verification checks the public input commits, every live or retired nomination in the regional review, the release binding, the hidden comparisons, the sibling models and the saved placement extensions. No genotype files, new measurements or local request database are required.
