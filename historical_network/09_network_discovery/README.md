# First batch from Genetic Network Discovery

The independent **Genetic Network Discovery** repository now maintains the search code and its running record of work. This study retains the public screens, the evidence from the underlying relationship studies and a fixed copy of the first decisions. The tool's first public panel uses this repository through the [single-person search](../../modern_placement/08_single_seed/README.md) at revision `7b2d8fd`. The [manifest](outputs/inputs.tsv) identifies tool revision `8f2e37b` and the [source register](outputs/sources.tsv) gives the originating tables.

## Where expansion starts

The [six initial requests](outputs/batch.tsv) all begin at Erfurt. Five lead to people buried in present-day Hungary and one to a person in Austria, roughly 550–800 CE. The selection rule favors people who have both an adequate comparison group and other measured leads that could be pursued after a successful check. The earlier screens covered many people in this region and period. None of the 71 proposed comparisons through Tàrrega had five usable peers. These choices reflect the opportunities offered by the sample. Their concentration cannot establish a migration route.

The two people buried at Kunszállás-Fülöpjakab and Szarvas account for 20 and 19 potential destinations respectively. Some destinations recur. If all six comparisons pass, the [older stratified screen](../../modern_placement/04_backward/README.md) contains [97 candidate windows for 56 pairs involving 31 distinct earlier people](outputs/opportunities.tsv). This is the opportunity for a broader search. To follow a modern person's DNA, each intervening match must also sustain a continuous overlap on that person's starting chromosome.

The [directed example](outputs/directed.tsv) illustrates the difference. Given Bray participant B0010, the tool first proposes the chromosome 1 comparison between I14736 at Erfurt and I26752 at Osijek. That particular interval has a direct reason for investigation even though the panel offers no onward nominations from the Osijek burial. The two modern partners in the [other worked case](outputs/overlap.tsv) recover the previously described 8.65-centimorgan overlap with the Tàrrega–Erfurt pair. Both directions refer to the same modern pair.

## Evidence status

All six requests remain pending. The status `issued` means the tool recorded them in its local register. The primary relationship study still needs to supply new measurements. The [replay](outputs/handoff.tsv) tested the handoff using only two already studied pairs with their evidence withheld, then returned in sequence. The tool waited for the first check before selecting the next person. That test establishes the behavior of the search.

The [inventory](outputs/inventory.tsv) includes 287 earlier proposals through the medieval network, 12 from the two additional Erfurt people and 622 potential follow-ups from the older stratified sample. Four [reserved comparisons](outputs/held.tsv) involve people in the existing forecast study. Three occur in the initial pool and one among the follow-ups. The [opening search](outputs/summary.tsv) had 296 eligible requests.

## Reproducing this record

From this directory, run `python3 -B verify.py` to compare the copy with the study tables. With both repositories side by side, `python3 -B verify.py --tool ../../../genetic-network-discovery` also reads the pinned Git objects from the tool and checks every exported file. The [snapshot reader](snapshot.py) imports compact tables only. Use a separately identified snapshot for later releases so that these first decisions remain reproducible.
