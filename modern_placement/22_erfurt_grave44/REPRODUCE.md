# Methods and reproduction

## Sources and selection

The [design](DESIGN.md) preceded scoring. We nominated grave 44 from two known facts, a matching coarse Y label and overlap of two archived chromosome 5 calls. We fixed the [Y marker rules](Y_CHECK.md) after seeing the terminal labels and before extracting the three public rows. The [exact set of pedigrees](HISTORIES.md) preceded the five-person comparison. The parent–child checks and [original read checks](READ_CHECK.md) followed inspection of the genotype patterns. These analyses address a selected lead. They cannot estimate a discovery probability for the whole network.

The [inventory](outputs/inputs.tsv) gives source revisions and SHA-256 digests. The [Erfurt publication](https://doi.org/10.1016/j.cell.2022.11.002) supplied the original group labels and family records. The genotype and annotation release is the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW). All coordinates use GRCh37. The [sample ledger](outputs/people.tsv) preserves all 33 people, dates and ages, coverage, damage, contamination fields, assay and exclusions. The boy, mother and man have damage warnings. All five study individuals passed the archive filters on the same 1240k capture assay. The woman and man have broad cemetery dates of 1250–1400 CE. The family fit caps death at 1349 and uses the age and parent constraints of [Study 21](../21_erfurt_grave45/REPRODUCE.md).

The discovery panel includes 22 Erfurt people. Of those, 20 have an eligible imputation record. For three controls the archived imputation used capture and the direct observation used shotgun sequence. [Preparation](prepare.py) checks the assay aliases against the prior identity review. The boy's sister has single-allele observations only. We used the [Study 15 reader](../15_erfurt_transmissions/sources.py) to verify the public map, two allele orientations, reserved sites and direct observations. Of 43,834 aligned chromosome 5 positions, 43,832 passed its allele and map checks. At both probability cutoffs we checked that the stored copy count reproduced the most probable genotype.

## Lineage comparison

[Discovery](lineages.py) uses the unchanged Jewish panel at portable network revision b59af67 and its family file. Each source layer binds its observations to that panel. We used the published names, automatic nomenclature, terminal mutations and a separate mapping of those terminal labels to the newer tree in separate calls. This prevents different nomenclatures from masquerading as independent samples. Manual overrides remain in the inventory. The original archive warnings remain visible as specimen metadata. These reported names receive no marker-supported status. Neither the lineage layer nor the triangulation changes the network.

The supplied [tree extract](outputs/tree.tsv) follows exact node names on the [YFull R-Z2103 tree, version 14.08.00](https://www.yfull.com/tree/R-Z2103/). The archive labels were originally assigned using version 12.03. The HTML digest identifies the page retrieved for this comparison. [The parser](branches.py) extracts only the paths leading to the three labels. An updated live page may have a different digest. The fixed branch extract is sufficient to replay Discovery. The [comparison ledger](outputs/lineages.tsv) distinguishes shared spelling, distinct names and unresolved evidence. The known mother and children and the three people in the overlap were also tested on [70 trio templates](outputs/trios.tsv) per query, with [line continuity](outputs/paths.tsv) checked independently of the autosomal likelihoods.

The [range requests](fetch.sh) retrieved 48 bytes of header and three rows of 308,254 bytes each from the 7,117,276,654-byte transposed public file. We repeated the requests, checked the response ranges, hashed both copies and verified the complete sample and SNP lists against the archive MD5 values. The [row checks](outputs/range_audit.tsv) compare each man's overlapping autosomal genotypes with the earlier public cache after orienting both alleles. Missing observations stay missing. Positions on chromosome 24 in the nonrecombining region supply the Y calls.

[Marker analysis](markers.py) maps exact branches using the [pinned Yleaf hg19 position table](https://github.com/genid/Yleaf/blob/eaf7b30fd50ec015360f2e0d64b23be7e0929d2f/yleaf/data/hg19/new_positions.txt). A coordinate with more than one distinct branch or change is ineligible. Multiple names for a single change count once. We require matching ancestral and derived bases on the array. [All Y differences](outputs/y_pairs.tsv) include errors, unclassified mutations and other sources of disagreement. Only observed, oriented states at the selected [named positions](outputs/y_sites.tsv) can distinguish paths. No result here reconstructs the archive's full classifier.

## Chromosome 5 and the family fit

[Interval analysis](interval.py) uses inclusive physical positions from the original segment file. Flanks exclude overlap positions. The [phase table](outputs/phase.tsv) counts disagreements across eight fixed choices ordered boy, woman, man. A position counts once if any selected copy differs. The separate-copy score allows the woman to supply opposite copies to the two matches. At an opposing homozygote, two people have different alleles on both copies. Such a contradiction persists under any phase unless a genotype is wrong. [Pair tests](outputs/pairs.tsv) use their own coverage and report conflicts on the common grid too. The [intervals without opposing homozygotes](outputs/runs.tsv) describe gaps between conflicts. Their endpoints are selected from the observed data.

[Direct tests](outputs/direct.tsv) use Study 6's two disjoint reserved sets. For each pair the reference rate uses every jointly called autosomal site in that set outside the test bounds. The script reproduces the earlier boy and mother comparisons with grave 45 on chromosome 5 and grave 44 on chromosome 22. [The matched comparisons](outputs/controls.tsv) replace grave 44 with each remaining imputed person except the boy, his mother and grave 45. Both triples use identical positions in each comparison. The [counts](outputs/control_counts.tsv) summarize how many replacements give fewer, equal or more disagreements. The peers share data, and some could share ancestry.

[Parental votes](outputs/votes.tsv) compare the children's inferred transmissions against target homozygotes or direct target alleles. A mother and son who are both heterozygous leave the transmitted allele open. Opposite homozygotes in a mother and son are inconsistent and excluded. The daughter contributes when her observed allele differs from both maternal copies. A discordant single observation can come from the target's other copy. The archived ordered strings have no per-site phase confidence. The [additional copy checks](outputs/copy_checks.tsv) count changes in which parental string agrees with a homozygous child. For grave 45 the comparable observations are the opposite male homozygotes. We then counted the woman’s directly observed alleles at those same sites, preserving the full set of conflicts.

The [family fit](fit.py) uses Genetic Kinship 0.2.0 at b078a96. The five people are observed together with their actual missing calls. The 24 references exclude the five, the earlier quality exclusion, the daughter of I14904 and both recorded relatives of I14855. Study 21's masks and allele-count rules apply. The model averages over transmissions and single-allele sampling with a 0.5% error assumption and beta-distributed allele frequencies based on the reference observations. It resets at each chromosome. It spaces all markers and transversions independently. [Five batches](outputs/batches.tsv) fit the 25 histories, repeating the same baseline and checking that every chromosome agrees before subtraction. The [retained set](outputs/fits.tsv) includes scores within two natural log units of the highest. [Each omission](outputs/omissions.tsv) subtracts one chromosome. The 14 chromosomes exclude the eight named in the design. The complete fit reuses both subsets. The chromosome sets test sensitivity to selection and the two marker sets overlap. Endogamy, more complex histories and estimation errors limit interpretation. No joint probabilities combine these scores with lineage assignments.

## Original reads

We checked the [boy's run](https://www.ebi.ac.uk/ena/browser/view/ERR9847107) and the [grave 44 run](https://www.ebi.ac.uk/ena/browser/view/ERR9837046) against their ENA metadata, byte counts, MD5 and SHA-256. The [read extractor](reads.py) rechecks GRCh37 chromosome lengths and read-group identities. It keeps primary, mapped, passing, nonduplicate alignments with mapping and base quality at least 30, excluding unknown mapping quality. It trims three bases at each end, groups by read group and template name, and counts only one consistent allele per template per position. We processed each alignment twice and compared every count before removing the completed temporary file and index.

[The boy's ledger](outputs/I14853.AG_reads.tsv) and [the man's ledger](outputs/I13865.AG_reads.tsv) report both bases, the number of templates supporting each, other bases and disagreement within a template. On the Y chromosome the first base is ancestral and the second derived. On chromosome 5 they are the boy’s and the man’s predicted homozygous alleles respectively. The 57 Y positions follow the same reference filters as the array, extending to sites absent from that array. The 26 chromosome 5 positions are selected by opposite male homozygotes where the woman is also typed. The strict flag retains those meeting 0.999 in all three people. A read supporting the expected base can still come from a heterozygote.

[The summary](summarize.py) uses unanimous calls from one or more templates and repeats with at least two. In the Y tables an expected call is derived on the assigned path and ancestral on the other male's divergent path. The terminal subset is part of the assigned path. The pairwise test counts the same physical positions observed in both males. The positive markers on R-Y19847 are Y19858 at 7,554,056, Y19857 at 8,655,736 and Y19850 at 16,842,459. The boy has three templates carrying the ancestral allele at Y19858 and one carrying the ancestral allele at FGC62957 at 16,433,964. Neither of these observations specifies the boy's own terminal branch.

## Reproduction

The compact verification requires only Python's standard library. From this directory run the following. The second command additionally reads the three pinned Git trees, stages the source snapshots in ignored storage, recomputes the lineage searches and checks the family catalogue. It requires the neighboring genetic-network-discovery and genetic-networks repositories. If the original versioned HTML is present at `work/ytree.html`, it also verifies the tree extraction.

```sh
python3 -B verify.py
python3 -B verify.py --sources
python3 -B figure.py
```

For a numerical replay copy the study, compact outputs and staged `work/inputs/` to a dedicated directory under the workstation's public study root. [Preparation](prepare.py) locates the pinned public GRCh37 observations, SNP list, annotation, reserved observations and imputed chromosome 5 file in their established cache locations. The [runner](run.sh) uses Python 3.11.18, NumPy 2.4.6, h5py 3.16.0 and pysam 0.24.1, low CPU and I/O priorities and one numerical thread. The C++ likelihood code compiles locally on the workstation. Supply new output directory names on a repeat.

```sh
bash fetch.sh
bash replay.sh crosscheck
```

The [public range acquisition](fetch.sh) fetches the sample and marker lists, the header and three packed rows twice, the pinned Yleaf table and metadata for the two read files. [The numerical replay](replay.sh) compares 18 numerical tables with their archived copies. The final fresh replay reproduced all 18 tables byte for byte in 7.77 seconds across the five numerical commands. Peak process memory was 1.66 GiB in preparation. Repeating an original read extraction additionally requires its European Nucleotide Archive file. The following commands use the previously prepared marker grid, retrieve one alignment at a time with four resumable connections, and verify the completed alignments. Keep partial data and their aria2 control files together through any interruption.

```sh
bash run.sh reads.py I14853.AG crosscheck/prep crosscheck/boy
bash run.sh reads.py I13865.AG crosscheck/prep crosscheck/man
for file in work/crosscheck/{boy,man}/*.tsv; do
    cmp "$file" "outputs/$(basename "$file")"
done
python3 -B summarize.py
python3 -B verify.py
```

The two alignments totaled 588,544,321 bytes. The resumable pilot and transfers took about 215 seconds including checksum checks. Indexing, extraction and repeated counts added about six seconds. File digests are recorded in the ledgers for [grave 50](outputs/I14853.AG_file.tsv) and [grave 44](outputs/I13865.AG_file.tsv). Each run used less than 180 MiB for the read check. The output holds compact counts. Large public inputs, temporary arrays and read alignments stay outside Git.
