# Identifier mapping

Gene identifiers are namespaces, not strings. `TP53`, `7157`, `ENSG00000141510` and `P04637` can all mean the same gene, and a tool that matches them as plain text will happily compare a symbol list against an Ensembl gene-set collection and report nothing. That empty result looks like a negative finding, which is why this project treats it as an error.

## What the tool checks before it analyses anything

1. **Namespace of the input** (significant list, background, or ranked IDs) and **of the gene-set members**, from identifier shape: `ENSG...`/`ENST...` Ensembl, all digits Entrez, `P04637`-style UniProt, otherwise gene symbol, otherwise unknown.
2. **If no `--id-map` is given and the two namespaces differ**, the run stops:
   `input identifiers look like gene_symbol but the gene sets look like ensembl_gene (...)`. Nothing is written.
3. **If zero input identifiers appear in any gene set**, the run stops even when both sides look like the same namespace, because a mismatch inside one namespace (retired IDs, different organism, different gene-set release) produces the same silent zero.
4. **If the overlap is non-zero but below `--warn-overlap-fraction`** (default 5%), the run proceeds and warns on stderr and in the report.

## Map file format

Tab-separated, header required, extra columns ignored:

```text
# source: HGNC complete set (symbol -> Ensembl gene ID)
# version: HGNC download 2026-12-29
from_id	to_id
TP53	ENSG00000141510
```

Lines starting with `#` are provenance. They are copied into the JSON and HTML metadata (`map_source`, `map_version`), so a result always records which mapping produced it.

## Directions

- `--id-map-direction input-to-sets` (default): the user's identifiers are translated into the gene-set namespace. Use this when your DE results are in one namespace and the GMT is in another.
- `--id-map-direction sets-to-input`: gene-set members are translated into your namespace. Use this when the gene-set collection is easier to convert than your results, or when you want set sizes to reflect your own identifiers.

## What gets recorded

Every run with a map writes `<out>_id_mapping.tsv` with one row per input identifier and a status of `mapped`, `one_to_many` or `unmapped`, and puts counts in the JSON metadata and the HTML report:

- `input_ids`, `mapped_ids`, `unmapped`, `one_to_many`, `collapsed_to_existing_target`
- `unmapped_examples` and `one_to_many_examples` (first ten and first five, for a quick look)
- `overlap_with_gene_sets` and `overlap_fraction` after mapping

For ORA, an input that maps to several targets contributes all of them to both the significant list and the background. For GSEA, two inputs that land on the same target cannot both keep a rank, so the larger absolute score is kept and the dropped row appears in the audit with `collision_rule` stated in the metadata.

## Worked example

```bash
python -m pathway_enrichment_studio ora \
  --significant examples/panel_significant_symbols.txt \
  --background examples/panel_background_symbols.txt \
  --gmt data/reactome_v99_human_panel.gmt \
  --id-map data/id_map_symbol_to_ensembl.tsv \
  --organism 'Homo sapiens' --id-type 'gene symbol' --out results/panel_ora
```

Run the same command without `--id-map` and it exits 2 with the namespace error above; that behaviour is covered by `tests/test_ids.py::test_cli_refuses_symbol_against_ensembl_without_a_map`.

## Limits

The tool does not fetch mappings. It reads the file you give it, so the mapping's own version, coverage and one-to-many policy are your responsibility to document. The bundled map covers only the genes in the bundled panel (`data/manifest.json`).
