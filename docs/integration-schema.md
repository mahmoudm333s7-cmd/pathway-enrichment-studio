# Differential-expression handoff schema

The shared handoff format between `rnaseq-differential-expression`, `gene-expression-explorer`, and this project is a tab-separated file with one row per tested gene. Required canonical fields:

| Field | Meaning |
|---|---|
| `gene_id` | Stable gene identifier in the declared namespace |
| `gene_symbol` | Optional display symbol; never use as a substitute for a missing stable ID without documenting it |
| `baseMean` | Mean normalized abundance as emitted by the DE engine, if available |
| `log2FoldChange` | Signed effect estimate |
| `stat` | Signed test statistic (preferred GSEA ranking input) |
| `pvalue` | Raw p-value |
| `padj` | Multiple-testing adjusted p-value |
| `organism` | Scientific organism name |
| `genome_assembly` | Assembly/version used for quantification, when applicable |
| `id_type` | Ensembl, Entrez, gene symbol, or another explicit namespace |

For ORA, define `significant` from a predeclared adjusted-p-value/effect-size rule and define `background` as genes actually tested/eligible for detection by the differential-expression workflow. Do not use all genes in the genome by default. For GSEA, rank all valid tested genes by a signed statistic such as the Wald statistic; do not rank only the significant subset. Resolve duplicate IDs and document any ID mapping before analysis.

From 0.2.0 the CLI requires only `gene_id` and the chosen score column for GSEA. Organism and ID namespace are explicit CLI metadata. ORA takes separate one-ID-per-line significant and background files. Identifier conversion is explicit: `--id-map` takes a `from_id`/`to_id` TSV, the run refuses a namespace mismatch or zero overlap instead of returning an empty result, and every mapping outcome is written to `<out>_id_mapping.tsv` (see `docs/id-mapping.md`). Direct adapter commands are still planned.
