# Jewish Genetics

Standalone public ancient-DNA and population-genetics research repository investigating medieval and historical Jewish community structure, cross-site biological kinship, founder bottlenecks, and diaspora connectivity.

## Active Study Tracks

- **[Tàrrega and Erfurt](tarrega_erfurt_kinship/README.md)**. Six studies examine the relationship between a man buried in a July 1348 mass grave at Tàrrega (ROQ7) and a woman buried individually in Erfurt’s Jewish cemetery (I14852). They share 1,183 centimorgans of autosomal DNA. Among the [paternal relationships modeled](tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md#sex-specific-recombination-bayesian-pedigree-posterior), the simulations favor third-degree kinship. Second-degree kinship remains possible. The studies place their relationship in the context of medieval Jewish communities at Tàrrega, Erfurt and Norwich.
- **[Medieval Tsarfat](medieval_tsarfat/README.md)**. Three studies use burials in Norwich, Tàrrega and Erfurt to examine connections with northern French Jewry and compare medieval groups with living Jewish communities. The [study of demographic separation](medieval_tsarfat/03_demographic_separation/README.md) finds greater recent relatedness within the Erfurt core than across the Erfurt and western Tàrrega groups. The date of any separation between Tsarfat and Ashkenaz remains open.
- **[Medieval Jewish communities and their descendants](medieval_jewish_diaspora/PLAN.md)**. Six studies examine Mediterranean connections and the formation of Ashkenaz.
  - [The Tàrrega comparison](medieval_jewish_diaspora/01_sepharad_diaspora/README.md) and [the tests of shared segments](medieval_jewish_diaspora/04_sepharad_segments/README.md) find evidence for shared ancestry across five Mediterranean Jewish samples. The Moroccan and Italian samples differ most in how often they match people buried at Erfurt. [Living Italian Jews in the comparison](medieval_jewish_diaspora/06_italian_ashkenazi/README.md) share more DNA per pair with Ashkenazi participants than either Moroccan or Turkish Jews. The timing remains open.
  - [The formation of eastern Ashkenaz](medieval_jewish_diaspora/02_eastern_ashkenaz/README.md) and [the choice of European references](medieval_jewish_diaspora/03_eastern_affinity/README.md) examine the eastern Eurasian affinity of one group at Erfurt. [A comparison using earlier medieval burials](medieval_jewish_diaspora/05_eastern_routes/README.md) finds that samples from Poland and the Volga–Oka region can jointly account for this affinity. The test has limited power to distinguish a separate contribution.

## Repository Conventions

- **Public data only:** Every analysis uses strictly public ancient and modern genomic datasets cited by accession and verified via SHA-256 manifests (`outputs/inputs.tsv`).
- **Pre-registered studies:** Each study directory records its competing hypotheses, controls, validation gates, and identifiability limits before scoring.
- **Tracked vs. gitignored artifacts:** Scripts, design/plan documents, provenance manifests, compact TSV results (`outputs/*.tsv`), figures, and verification scripts (`verify.py`) are tracked in Git. Raw alignments, genotype matrices, and large intermediates stay inside gitignored `work/` directories.
