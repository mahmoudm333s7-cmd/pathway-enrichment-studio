# Pathway Enrichment Studio

A small, reproducible downstream functional-enrichment tool for gene-level differential-expression results. It does **not** perform differential expression. It accepts significant gene lists for over-representation analysis (ORA) or a signed ranked list (for example, a DESeq2 Wald statistic) for preranked GSEA.

Two guarantees drive the design:

- **No silent identifier mismatch.** If the input identifiers and the gene-set identifiers are in different namespaces, or if nothing overlaps, the run stops with an error instead of reporting an empty table.
- **No silent universe substitution.** The ORA background is mandatory and must come from the experiment.

## Installation

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# macOS/Linux: source .venv/bin/activate
python -m pip install -e . pytest
python -m pytest -q
```

The analysis core uses only the Python standard library.

## Quick start with the bundled data

The repository ships a real slice of Reactome (12 human pathways, Ensembl gene IDs) and a symbol-to-Ensembl map for those genes, so the tool runs without hunting for a GMT:

```bash
# ORA: the demo gene list is in symbols, the gene sets are in Ensembl IDs
python -m pathway_enrichment_studio ora \
  --significant examples/panel_significant_symbols.txt \
  --background examples/panel_background_symbols.txt \
  --gmt data/reactome_v99_human_panel.gmt \
  --id-map data/id_map_symbol_to_ensembl.tsv \
  --organism 'Homo sapiens' --id-type 'gene symbol' \
  --database-version 'Reactome v99' --out results/panel_ora

# Preranked GSEA on the same panel
python -m pathway_enrichment_studio gsea \
  --ranked examples/panel_ranked.tsv --score-column stat \
  --gmt data/reactome_v99_human_panel.gmt \
  --id-map data/id_map_symbol_to_ensembl.tsv \
  --organism 'Homo sapiens' --id-type 'gene symbol' \
  --database-version 'Reactome v99' --permutations 1000 --seed 7 --out results/panel_gsea
```

Sources, versions and rebuild steps are in `data/manifest.json` and `data/README.md`. The demo gene lists are synthetic selections over the real panel: they exercise the tool and the mapping path, and they are not a biological result.

## Web UI

`app.py` is a Streamlit front end over the same functions the CLI uses, so the numbers and the mapping
audit match a command-line run on the same inputs.

![The app after an ORA run on the bundled panel](docs/screenshot.png)

```bash
python -m pip install -r requirements.txt
streamlit run app.py
```

Upload a significant list or a ranked table, keep the bundled panel or bring your own GMT, set the size
limits, permutations and seed, then read the results table, a bar chart of the top gene sets and the
identifier-mapping audit. A namespace mismatch or zero overlap appears as a clear message, never as an
empty table. Deploying it on Hugging Face Spaces or Streamlit Community Cloud: `docs/deployment.md`.

A hosted copy of the same analysis runs at **https://pathway-enrichment-studio.vercel.app** (Vercel Hobby,
static page plus one Python function, same package and same bundled panel). Deployment notes for that, for
Hugging Face Spaces and for Streamlit Community Cloud: `docs/deployment.md`.

The hosted page includes **Load example data** for both ORA and GSEA. Select a method, load the
synthetic example, then run the analysis. Results can be downloaded as TSV alongside an analysis
JSON manifest containing effective settings, software version and SHA-256 input fingerprints.
The manifest does not contain the input gene lists. To reproduce a run, retain the original files
and the manifest. Rebuild the bundled web example with `python scripts/build_web_examples.py`.

The hosted page sends uploaded files to the analysis server when you run a request. Avoid uploading
confidential or sensitive data. Use the local CLI for private analysis.

## ORA: use a defensible background

```bash
python -m pathway_enrichment_studio ora \
  --significant significant_gene_ids.txt \
  --background all_tested_gene_ids.txt \
  --gmt gene_sets.gmt \
  --organism 'Homo sapiens' --id-type Ensembl \
  --database-version 'GO release YYYY-MM' \
  --min-size 10 --max-size 500 --out results/ora
```

Supply the genes that were actually eligible to be detected/tested in the experiment (or another scientifically justified universe). Significant genes must be a subset of it. The tool does not silently substitute the whole genome.

## Identifier mapping

The tool matches identifiers as exact strings, and it refuses to do that quietly.

- Without `--id-map`, a run stops when the input looks like one namespace and the gene sets look like another (for example gene symbols against a GMT of Ensembl IDs), and it also stops when zero input identifiers appear in any gene set.
- With `--id-map map.tsv`, identifiers are mapped explicitly and every mapping outcome is recorded: mapped, unmapped, one-to-many, and IDs collapsed onto a target that another input already reached. The audit is written to `<out>_id_mapping.tsv` and into the JSON and HTML reports.
- A low but non-zero overlap warns on stderr and in the report instead of passing silently.

The map file is a TSV with `from_id` and `to_id` columns plus optional `# source:` / `# version:` provenance lines; `--id-map-direction sets-to-input` maps the gene sets into the input namespace instead. Details and worked examples: `docs/id-mapping.md`.

## Preranked GSEA

Input TSV must contain `gene_id` and a signed numeric score column. Example:

```text
gene_id	stat
ENSG000001	5.42
ENSG000002	-3.17
```

```bash
python -m pathway_enrichment_studio gsea \
  --ranked differential_expression.tsv --score-column stat \
  --gmt gene_sets.gmt --organism 'Homo sapiens' --id-type Ensembl \
  --database-version 'Reactome YYYY-MM' \
  --permutations 1000 --seed 7 --out results/gsea
```

Use a signed statistic (e.g. Wald statistic), not an unranked list of significant genes. Ties are sorted deterministically by gene ID. Duplicate IDs and non-finite scores are rejected. When two input IDs map to the same gene-set ID, the larger absolute score is kept and the dropped row is recorded in the audit.

## Gene-set format and identifiers

GMT is one pathway per line: pathway name, description, then member IDs separated by tabs. Choose the correct organism and ID namespace before running. Prepare and document mappings upstream, and retain unmapped/ambiguous-ID counts in your analysis notes; the tool now writes those counts for you.

## Statistics and interpretation

- ORA uses the hypergeometric upper tail and Benjamini–Hochberg adjustment across all gene sets
  passing the size limits after intersection with the background. Zero-overlap sets are included
  with p=1 so the testing family does not depend on the observed significant list.
- GSEA uses a weighted running-sum score and reproducible **gene-set permutations**. Its empirical p-values use a +1 correction; adjusted values are BH-adjusted p-values, not the classic GSEA FDR q-value. Gene-set permutations do not preserve gene-gene correlation as phenotype-label permutations can.
- Gene-set size limits are configurable. Empty or out-of-universe inputs are rejected.
- Outputs: JSON with analysis metadata (including the full identifier-mapping audit), TSV results, a mapping-audit TSV, and a portable HTML report.
- Enrichment indicates over-representation or rank association. It does not prove pathway activation, causality, or a molecular mechanism.

## Validation

`validation/gseapy_comparison.md` compares this implementation against GSEApy 1.3.2 on identical inputs (same gene sets, background, list and ranking). GSEApy omits zero-overlap ORA terms. The comparison restores them with p=1 and recalculates BH with SciPy over the same testing family. Previous recorded results predate this correction. Headline results for GSEA:

- Preranked GSEA: enrichment scores agree to 4e-15, NES Spearman correlation 1.0, identical top five gene sets.

Regenerate with `python validation/compare_with_gseapy.py` after installing `validation/requirements.txt`. clusterProfiler was not used: R and Bioconductor were not available in the validation environment.

## Roadmap

1. Versioned offline GMT acquisition for GO/Reactome/KEGG with provenance manifests beyond the bundled panel.
2. One-to-many and ambiguous mapping reports for the gene-set side of a full identifier conversion (symbol aliases, retired Ensembl IDs).
3. Enrichment-map and network visualizations beyond the current bar chart.
4. Adapter schemas for the RNA-seq CLI and Gene Expression Explorer.

## License

MIT
