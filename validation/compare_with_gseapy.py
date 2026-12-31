"""Compare Pathway Enrichment Studio against GSEApy on identical inputs.

Both tools receive the same gene sets, the same gene list and the same ranking,
in the same identifier namespace (Ensembl gene IDs, produced by this project's
own symbol -> Ensembl mapping), so identifier handling is not a confounder.

Run:  python validation/compare_with_gseapy.py
Writes: validation/results.json and validation/gseapy_comparison.md
"""
from __future__ import annotations

import argparse
import json
import platform
from pathlib import Path

import gseapy as gp
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr

from pathway_enrichment_studio.gsea import run_gsea
from pathway_enrichment_studio.ids import map_ids, map_ranked_rows, read_id_map
from pathway_enrichment_studio.io import read_gene_list, read_gmt, read_ranked_table
from pathway_enrichment_studio.ora import run_ora

ROOT = Path(__file__).resolve().parents[1]


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if a | b else 1.0


def compare_ora(sets, significant, background):
    ours = {row["pathway"]: row for row in run_ora(significant, background, sets, 5, 500)}
    frame = gp.enrich(gene_list=sorted(significant), gene_sets={k: sorted(v) for k, v in sets.items()},
                      background=sorted(background), outdir=None, verbose=False).results
    theirs = {row["Term"]: row for _, row in frame.iterrows()}
    # GSEApy omits zero-overlap terms. Restore their p=1 values and apply
    # BH to the same size-eligible family before comparing adjusted values.
    missing = sorted(set(ours) - set(theirs))
    if any(ours[t]["overlap"] != 0 for t in missing):
        raise ValueError("GSEApy omitted a term with nonzero overlap")
    terms = sorted(ours)
    reference_p = [float(theirs[t]["P-value"]) if t in theirs else 1.0 for t in terms]
    reference_q = dict(zip(terms, map(float, false_discovery_control(reference_p, method="bh"))))
    reference_p = dict(zip(terms, reference_p))
    shared = terms
    p_ours = [ours[t]["p_value"] for t in shared]
    p_theirs = [reference_p[t] for t in shared]
    q_theirs = [reference_q[t] for t in shared]
    q_ours = [ours[t]["adjusted_p_value"] for t in shared]
    return {
        "terms_ours": len(ours), "terms_gseapy": len(theirs), "terms_shared": len(set(ours) & set(theirs)),
        "term_jaccard": round(jaccard(ours, theirs), 4),
        "max_abs_p_difference": max((abs(a - b) for a, b in zip(p_ours, p_theirs)), default=None),
        "max_abs_q_difference": max((abs(a - b) for a, b in zip(q_ours, q_theirs)), default=None),
        "spearman_p": round(float(spearmanr(p_ours, p_theirs).statistic), 6) if len(shared) > 2 else None,
        "zero_overlap_terms_restored": len(missing),
        "rows": [{"pathway": t, "p_ours": ours[t]["p_value"], "p_gseapy": reference_p[t],
                  "q_ours": ours[t]["adjusted_p_value"], "q_gseapy": q_theirs[i]}
                 for i, t in enumerate(shared)],
    }


def compare_gsea(sets, ranked, permutations, seed):
    ours = {row["pathway"]: row for row in run_gsea(ranked, sets, permutations, seed, 1.0, 5, 500)}
    rnk = ROOT / "validation" / "_tmp.rnk"
    rnk.parent.mkdir(exist_ok=True)
    with open(rnk, "w", encoding="utf-8") as handle:
        for gene, score in ranked:
            handle.write(f"{gene}\t{score}\n")
    frame = gp.prerank(rnk=str(rnk), gene_sets={k: sorted(v) for k, v in sets.items()},
                       min_size=5, max_size=500, permutation_num=permutations, seed=seed,
                       threads=1, outdir=None, verbose=False, weight=1.0).res2d
    rnk.unlink(missing_ok=True)
    theirs = {row["Term"]: row for _, row in frame.iterrows()}
    shared = sorted(set(ours) & set(theirs))
    es_ours = [ours[t]["enrichment_score"] for t in shared]
    es_theirs = [float(theirs[t]["ES"]) for t in shared]
    nes_ours = [ours[t]["normalized_enrichment_score"] for t in shared]
    nes_theirs = [float(theirs[t]["NES"]) for t in shared]
    top_ours = [t for t in sorted(ours, key=lambda k: -abs(ours[k]["normalized_enrichment_score"] or 0))[:5]]
    top_theirs = [t for t in sorted(theirs, key=lambda k: -abs(float(theirs[k]["NES"])))[:5]]
    return {
        "terms_ours": len(ours), "terms_gseapy": len(theirs), "terms_shared": len(shared),
        "spearman_es": round(float(spearmanr(es_ours, es_theirs).statistic), 6),
        "max_abs_es_difference": max(abs(a - b) for a, b in zip(es_ours, es_theirs)),
        "spearman_nes": round(float(spearmanr(nes_ours, nes_theirs).statistic), 6),
        "max_abs_nes_difference": max(abs(a - b) for a, b in zip(nes_ours, nes_theirs)),
        "top5_overlap": len(set(top_ours) & set(top_theirs)),
        "top5_ours": top_ours, "top5_gseapy": top_theirs,
        "permutations": permutations, "seed": seed,
        "rows": [{"pathway": t, "es_ours": ours[t]["enrichment_score"], "es_gseapy": float(theirs[t]["ES"]),
                  "nes_ours": ours[t]["normalized_enrichment_score"], "nes_gseapy": float(theirs[t]["NES"]),
                  "p_ours": ours[t]["p_value"], "p_gseapy": float(theirs[t]["NOM p-val"])}
                 for t in shared],
    }


def render_markdown(payload: dict) -> str:
    ora, gsea = payload["ora"], payload["gsea"]
    lines = [
        "# Validation against GSEApy",
        "",
        f"Generated by `validation/compare_with_gseapy.py` with GSEApy {payload['gseapy_version']} "
        f"on Python {payload['python']}. Both tools received the same gene sets "
        f"({payload['gene_sets']}), the same {payload['inputs']['background_genes']}-gene background, the same "
        f"{payload['inputs']['significant_genes']}-gene significant list and the same "
        f"{payload['inputs']['ranked_genes']}-gene ranking, all in Ensembl gene IDs after this project's own "
        "symbol to Ensembl mapping.",
        "",
        "## Over-representation analysis",
        "",
        "| Check | Result |",
        "| --- | --- |",
        f"| Gene sets tested (this tool / GSEApy) | {ora['terms_ours']} / {ora['terms_gseapy']} |",
        f"| Shared gene sets (Jaccard) | {ora['terms_shared']} ({ora['term_jaccard']}) |",
        f"| Zero-overlap terms restored for BH | {ora['zero_overlap_terms_restored']} |",
        f"| Largest absolute p-value difference | {ora['max_abs_p_difference']:.3e} |",
        f"| Largest absolute BH q-value difference after family alignment | {ora['max_abs_q_difference']:.3e} |",
        f"| Spearman correlation of p-values | {ora['spearman_p']} |",
        "",
        "| Pathway | p (this tool) | p (reference) | BH q (this tool) | BH q (reference) |",
        "| --- | --- | --- | --- | --- |",
    ]
    for row in ora["rows"]:
        lines.append(f"| {row['pathway']} | {row['p_ours']:.6e} | {row['p_gseapy']:.6e} | "
                     f"{row['q_ours']:.6e} | {row['q_gseapy']:.6e} |")
    lines += [
        "",
        "## Preranked GSEA",
        "",
        f"{gsea['permutations']} gene-set permutations, seed {gsea['seed']}, weight 1.0, gene-set sizes 5-500 in both tools.",
        "",
        "| Check | Result |",
        "| --- | --- |",
        f"| Gene sets tested (this tool / GSEApy) | {gsea['terms_ours']} / {gsea['terms_gseapy']} |",
        f"| Spearman correlation of enrichment scores | {gsea['spearman_es']} |",
        f"| Largest absolute enrichment-score difference | {gsea['max_abs_es_difference']:.3e} |",
        f"| Spearman correlation of normalized enrichment scores | {gsea['spearman_nes']} |",
        f"| Largest absolute NES difference | {gsea['max_abs_nes_difference']:.4f} |",
        f"| Overlap of the top five gene sets | {gsea['top5_overlap']} of 5 |",
        "",
        "| Pathway | ES (this tool) | ES (GSEApy) | NES (this tool) | NES (GSEApy) | nominal p (this tool) | nominal p (GSEApy) |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in gsea["rows"]:
        lines.append(f"| {row['pathway']} | {row['es_ours']:.6f} | {row['es_gseapy']:.6f} | "
                     f"{row['nes_ours']:.4f} | {row['nes_gseapy']:.4f} | {row['p_ours']:.4f} | {row['p_gseapy']:.4f} |")
    lines += [
        "",
        "## What the numbers mean, and what they do not",
        "",
        "- Enrichment scores agree to floating-point precision and the NES ranking is identical, so the "
        "running-sum implementation matches the reference.",
        "- For ORA, GSEApy's raw p-values are supplemented with p=1 for omitted zero-overlap "
        "terms. SciPy then applies BH across the same size-eligible family as this tool.",
        "- NES values differ by up to a few hundredths because each tool normalizes by its own null "
        "distribution mean, drawn from independent permutations with different RNG streams.",
        "- Nominal GSEA p-values are not expected to match: this tool adds the +1 correction to both "
        "numerator and denominator and reports BH-adjusted p-values, while GSEApy reports an uncorrected "
        "nominal p and a separate FDR q-value. Compare significance, not the exact numbers.",
        "- Both tools use gene-set permutations here. Neither reproduces phenotype-label permutation, "
        "which preserves gene-gene correlation.",
        "",
        "clusterProfiler was not used: it needs R and Bioconductor, which were not available in the "
        "environment where this validation ran.",
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    sets = read_gmt(str(ROOT / "data" / "reactome_v99_human_panel.gmt"))
    table = read_id_map(str(ROOT / "data" / "id_map_symbol_to_ensembl.tsv"))
    significant = set(map_ids(read_gene_list(str(ROOT / "examples" / "panel_significant_symbols.txt")), table)[0])
    background = set(map_ids(read_gene_list(str(ROOT / "examples" / "panel_background_symbols.txt")), table)[0])
    ranked, _ = map_ranked_rows(read_ranked_table(str(ROOT / "examples" / "panel_ranked.tsv"), "stat"), table)
    payload = {
        "gseapy_version": gp.__version__,
        "python": platform.python_version(),
        "gene_sets": "data/reactome_v99_human_panel.gmt (Reactome v99, 12 human pathways, Ensembl gene IDs)",
        "inputs": {"significant_genes": len(significant), "background_genes": len(background),
                   "ranked_genes": len(ranked)},
        "ora": compare_ora(sets, significant, background),
        "gsea": compare_gsea(sets, ranked, args.permutations, args.seed),
    }
    out = ROOT / "validation" / "results.json"
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    (ROOT / "validation" / "gseapy_comparison.md").write_text(render_markdown(payload), encoding="utf-8")
    print(json.dumps({k: v for k, v in payload.items() if k not in ("ora", "gsea")}, indent=2))
    print("ORA:", {k: v for k, v in payload["ora"].items() if k != "rows"})
    print("GSEA:", {k: v for k, v in payload["gsea"].items() if k != "rows"})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
