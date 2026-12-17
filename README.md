# Jewish Genetics

Standalone public ancient-DNA and population-genetics research repository investigating medieval and historical Jewish community structure, cross-site biological kinship, founder bottlenecks, and diaspora connectivity.

## Active Study Tracks

- **[`tarrega_erfurt_kinship/`](tarrega_erfurt_kinship/README.md):** Follow-up and comparative investigations anchored by the apparent paternal-line second-degree relative pair linking 1348 CE Tàrrega (`ROQ7`) and 14th-century Erfurt (`I14852`), including within-cohort standing, `hapROH` founder-bottleneck analysis, diploid imputation / `ancIBD` confirmation, and internal Tàrrega substructure. See [`tarrega_erfurt_kinship/PLAN.md`](tarrega_erfurt_kinship/PLAN.md) for the full pre-registered research plan.

## Repository Conventions

- **Public data only:** Every analysis uses strictly public ancient and modern genomic datasets cited by accession and verified via SHA-256 manifests (`outputs/inputs.tsv`).
- **Pre-registered studies:** Each study directory records its competing hypotheses, controls, validation gates, and identifiability limits before scoring.
- **Tracked vs. gitignored artifacts:** Scripts, design/plan documents, provenance manifests, compact TSV results (`outputs/*.tsv`), figures, and verification scripts (`verify.py`) are tracked in Git. Raw alignments, genotype matrices, and large intermediates stay inside gitignored `work/` directories.
