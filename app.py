"""Streamlit front end for Pathway Enrichment Studio.

The app is a thin shell over the same library functions the CLI uses, so an
analysis run here and the same analysis run from the command line produce the
same numbers and the same identifier-mapping audit.

Run locally:  streamlit run app.py
"""
from __future__ import annotations

import math
import sys
import tempfile
from pathlib import Path

import altair as alt
import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parent
if not (ROOT / "data" / "reactome_v99_human_panel.gmt").exists() and (ROOT.parent / "data").is_dir():
    ROOT = ROOT.parent  # app launched from a subdirectory, e.g. a Space that keeps it in space/
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pathway_enrichment_studio.gsea import run_gsea  # noqa: E402
from pathway_enrichment_studio.ids import (DIRECTIONS, guard_namespaces, map_gene_sets, map_ids,  # noqa: E402
                                           map_ranked_rows, read_id_map)
from pathway_enrichment_studio.io import read_gene_list, read_gmt, read_ranked_table  # noqa: E402
from pathway_enrichment_studio.ora import run_ora  # noqa: E402

BUNDLED_GMT = ROOT / "data" / "reactome_v99_human_panel.gmt"
BUNDLED_MAP = ROOT / "data" / "id_map_symbol_to_ensembl.tsv"

st.set_page_config(page_title="Pathway Enrichment Studio", page_icon="🧬", layout="wide")


def _save_upload(uploaded, directory: Path, name: str) -> str:
    path = directory / name
    path.write_bytes(uploaded.getvalue())
    return str(path)


def _mapping_summary(blocks: dict) -> pd.DataFrame:
    rows = []
    for label, block in blocks.items():
        if not isinstance(block, dict):
            continue
        rows.append({"group": label, "input IDs": block.get("input_ids", 0),
                     "mapped": block.get("mapped_ids", 0), "unmapped": block.get("unmapped", 0),
                     "one-to-many": block.get("one_to_many", 0),
                     "collapsed": block.get("collapsed_to_existing_target", 0)})
    return pd.DataFrame(rows)


def _mapping_detail(ids, table, direction):
    rows = []
    for gene_id in sorted(ids):
        targets = table.targets(gene_id, direction)
        status = "unmapped" if not targets else ("one_to_many" if len(targets) > 1 else "mapped")
        rows.append({"input_id": gene_id, "mapped_ids": ", ".join(targets), "status": status})
    return pd.DataFrame(rows)


def main() -> None:
    st.title("Pathway Enrichment Studio")
    st.caption("Over-representation analysis and preranked GSEA for gene-level results. "
               "Identifier mapping is explicit and audited; a namespace mismatch is an error, not an empty table.")

    with st.sidebar:
        st.header("Analysis")
        mode = st.radio("Method", ["ORA", "Preranked GSEA"],
                        help="ORA uses a significant list and an explicit tested-gene background. "
                             "GSEA uses a ranked list with a signed statistic.")
        st.subheader("Gene sets")
        use_bundled = st.checkbox("Use the bundled Reactome v99 panel (12 human pathways)", value=True)
        gmt_upload = None
        if not use_bundled:
            gmt_upload = st.file_uploader("GMT gene-set file", type=["gmt", "txt"])
        st.subheader("Identifiers")
        map_choice = st.selectbox("Identifier map", ["Bundled HGNC symbol → Ensembl", "Upload a map", "No map"])
        map_upload = st.file_uploader("Map TSV with from_id and to_id columns", type=["tsv", "txt"]) \
            if map_choice == "Upload a map" else None
        direction = st.selectbox("Mapping direction", list(DIRECTIONS),
                                 help="input-to-sets translates your IDs into the gene-set namespace; "
                                      "sets-to-input translates the gene sets into yours.")
        st.subheader("Parameters")
        min_size, max_size = st.slider("Gene-set size limits", 1, 500, (5, 500))
        permutations = st.number_input("Permutations (GSEA only)", min_value=100, max_value=20000,
                                       value=1000, step=100)
        seed = st.number_input("Random seed", min_value=0, max_value=10**6, value=7, step=1)

    with st.form("inputs"):
        left, right = st.columns(2)
        with left:
            if mode == "ORA":
                significant_file = st.file_uploader("Significant gene list (one ID per line)", type=["txt", "tsv"])
                background_file = st.file_uploader("Background: tested genes (one ID per line)", type=["txt", "tsv"])
                ranked_file = None
            else:
                significant_file = background_file = None
                ranked_file = st.file_uploader("Ranked table (TSV with gene_id and a score column)",
                                               type=["tsv", "txt"])
                score_column = st.text_input("Score column", value="stat")
        with right:
            organism = st.text_input("Organism", value="Homo sapiens")
            id_type = st.text_input("Identifier type (as declared by you)", value="gene symbol")
            database_version = st.text_input("Gene-set database version", value="Reactome v99")
        submitted = st.form_submit_button("Run analysis", type="primary")

    if not submitted:
        st.info("Pick a method in the sidebar, upload your files, then run. "
                "The bundled Reactome panel and its symbol-to-Ensembl map are enough to try both methods "
                "with the demo inputs in `examples/`.")
        with st.expander("What this tool does and does not do"):
            st.markdown(
                "- ORA: hypergeometric upper tail with Benjamini-Hochberg adjustment, against a background you supply.\n"
                "- GSEA: weighted running sum with gene-set permutations and a +1 correction; adjusted values are "
                "BH-adjusted p-values, not the classic FDR q-value.\n"
                "- Enrichment is an association between your list and a gene set. It is not evidence of pathway "
                "activation, causality or mechanism.\n"
                "- Gene-set permutations do not preserve gene-gene correlation."
            )
        return

    try:
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            gmt_path = str(BUNDLED_GMT) if use_bundled else (
                _save_upload(gmt_upload, directory, "sets.gmt") if gmt_upload else None)
            if not gmt_path:
                st.error("Choose the bundled panel or upload a GMT file.")
                return
            gene_sets = read_gmt(gmt_path)

            table = None
            if map_choice == "Bundled HGNC symbol → Ensembl":
                table = read_id_map(str(BUNDLED_MAP))
            elif map_choice == "Upload a map":
                if not map_upload:
                    st.error("Upload a map file, or choose another identifier-map option.")
                    return
                table = read_id_map(_save_upload(map_upload, directory, "map.tsv"))

            blocks: dict = {}
            if mode == "ORA":
                if not significant_file or not background_file:
                    st.error("ORA needs both a significant list and a background list.")
                    return
                significant = read_gene_list(_save_upload(significant_file, directory, "significant.txt"))
                background = read_gene_list(_save_upload(background_file, directory, "background.txt"))
                if table and direction == "input-to-sets":
                    original = set(significant) | set(background)
                    significant, blocks["significant"] = map_ids(significant, table)
                    background, blocks["background"] = map_ids(background, table)
                    significant, background = set(significant), set(background)
                    detail = _mapping_detail(original, table, direction)
                elif table:
                    gene_sets, blocks["gene_sets"] = map_gene_sets(gene_sets, table)
                    detail = None
                else:
                    detail = None
                namespace = guard_namespaces(background, gene_sets, mapping_applied=bool(table))
                results = run_ora(significant, background, gene_sets, min_size, max_size)
                chart_column, chart_label = "adjusted_p_value", "BH-adjusted p-value"
            else:
                if not ranked_file:
                    st.error("GSEA needs a ranked table.")
                    return
                ranked = read_ranked_table(_save_upload(ranked_file, directory, "ranked.tsv"), score_column)
                if table and direction == "input-to-sets":
                    original = [gene for gene, _ in ranked]
                    ranked, blocks["ranked"] = map_ranked_rows(ranked, table)
                    detail = _mapping_detail(original, table, direction)
                elif table:
                    gene_sets, blocks["gene_sets"] = map_gene_sets(gene_sets, table)
                    detail = None
                else:
                    detail = None
                namespace = guard_namespaces([gene for gene, _ in ranked], gene_sets, mapping_applied=bool(table))
                results = run_gsea(ranked, gene_sets, int(permutations), int(seed), 1.0, min_size, max_size)
                chart_column, chart_label = "normalized_enrichment_score", "normalized enrichment score"
    except ValueError as error:
        message = str(error).replace("Supply --id-map with an explicit mapping",
                                     "Choose an identifier map in the sidebar")
        st.error(f"**Analysis stopped.** {message}")
        st.caption("Nothing was analysed. This message is the same one the command line prints; it exists so a "
                   "silent empty result cannot be mistaken for a negative finding.")
        return
    except OSError as error:
        st.error(f"Could not read an input file: {error}")
        return

    st.subheader("Identifier mapping")
    if table:
        summary = _mapping_summary(blocks)
        if not summary.empty:
            st.dataframe(summary, hide_index=True, use_container_width=True)
        st.caption(f"Input namespace: {namespace['input_id_type']['type']} · "
                   f"gene-set namespace: {namespace['gene_set_id_type']['type']} · "
                   f"overlap with gene sets: {namespace['overlap_with_gene_sets']} IDs "
                   f"({namespace['overlap_fraction']:.1%})")
        for warning in namespace["warnings"]:
            st.warning(warning)
        if detail is not None:
            with st.expander(f"Per-identifier mapping ({len(detail)} IDs)"):
                st.dataframe(detail, hide_index=True, use_container_width=True)
                st.download_button("Download mapping audit TSV", detail.to_csv(sep="\t", index=False),
                                   file_name="id_mapping.tsv", mime="text/tab-separated-values")
    else:
        st.caption(f"No map used. Input namespace: {namespace['input_id_type']['type']} · "
                   f"gene-set namespace: {namespace['gene_set_id_type']['type']} · "
                   f"overlap: {namespace['overlap_with_gene_sets']} IDs ({namespace['overlap_fraction']:.1%})")
        for warning in namespace["warnings"]:
            st.warning(warning)

    st.subheader("Results")
    if not results:
        st.warning("No gene set passed the size limits or overlapped the input. Nothing to report.")
        return
    frame = pd.DataFrame(results)
    ordered = ["pathway", "set_size", "overlap", "query_size", "background_size", "enrichment_score",
               "normalized_enrichment_score", "p_value", "adjusted_p_value", "genes", "leading_edge_genes"]
    frame = frame[[c for c in ordered if c in frame.columns] +
                  [c for c in frame.columns if c not in ordered]]
    frame = frame.sort_values(["adjusted_p_value", "p_value"]).reset_index(drop=True)

    st.write(f"{len(frame)} gene sets tested")
    display = frame.drop(columns=[c for c in ("genes", "leading_edge_genes") if c in frame.columns]).copy()
    for column in ("p_value", "adjusted_p_value"):
        if column in display:
            display[column] = display[column].map(lambda value: f"{value:.3e}")
    st.dataframe(display, hide_index=True, use_container_width=True)

    gene_columns = [c for c in ("genes", "leading_edge_genes") if c in frame.columns]
    if gene_columns:
        with st.expander("Gene lists behind each gene set"):
            st.dataframe(frame[["pathway"] + gene_columns], hide_index=True, use_container_width=True)

    top = frame.head(10).copy()
    if chart_column == "adjusted_p_value":
        top["chart"] = -top["adjusted_p_value"].map(lambda value: math.log10(max(value, 1e-300)))
        axis_label = "−log10(BH-adjusted p-value)"
    else:
        top["chart"] = top["normalized_enrichment_score"]
        axis_label = "normalized enrichment score (signed)"
    chart_data = top[["pathway", "chart"]].copy()
    chart_data["magnitude"] = chart_data["chart"].abs()
    chart = (
        alt.Chart(chart_data)
        .mark_bar()
        .encode(
            y=alt.Y("pathway:N", sort=alt.EncodingSortField(field="magnitude", order="descending"),
                    axis=alt.Axis(labelLimit=260, title=None)),
            x=alt.X("chart:Q", title=axis_label),
            tooltip=[alt.Tooltip("pathway:N", title="gene set"),
                     alt.Tooltip("chart:Q", title=axis_label, format=".4f")],
        )
        .properties(height=380)
    )
    st.altair_chart(chart, use_container_width=True)
    st.caption(f"Top {len(top)} gene sets by BH-adjusted p-value. Bars show the {axis_label}.")

    st.download_button("Download results TSV", frame.to_csv(sep="\t", index=False),
                       file_name=f"{mode.lower().replace(' ', '_')}_results.tsv",
                       mime="text/tab-separated-values")
    st.caption("Enrichment is an association, not a mechanism. Check the organism, the identifier mapping, "
               "the tested-gene background and the gene-set version before reading anything into these numbers.")


main()
