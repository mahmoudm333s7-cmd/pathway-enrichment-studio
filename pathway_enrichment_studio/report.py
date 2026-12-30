"""Portable JSON, TSV and HTML reporting."""
from __future__ import annotations
import csv
import html
import json
from pathlib import Path


def _write_mapping_audit(rows: list[dict], prefix: Path) -> str:
    path = str(prefix) + "_id_mapping.tsv"
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["input_id", "mapped_ids", "status"], delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return path


def write_outputs(results: list[dict], out_prefix: str, metadata: dict,
                  mapping_rows: list[dict] | None = None) -> dict[str, str]:
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    json_path = str(prefix) + "_report.json"
    tsv_path = str(prefix) + "_results.tsv"
    html_path = str(prefix) + "_report.html"
    payload = {"metadata": metadata, "results": results}
    Path(json_path).write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    fields = ["pathway", "set_size", "overlap", "query_size", "background_size", "enrichment_score",
              "normalized_enrichment_score", "p_value", "adjusted_p_value", "genes", "leading_edge_genes"]
    with open(tsv_path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in results:
            writer.writerow({k: ",".join(map(str, row[k])) if isinstance(row.get(k), list) else row.get(k, "") for k in fields})
    paths = {"json": json_path, "tsv": tsv_path, "html": html_path}
    if mapping_rows is not None:
        paths["id_mapping"] = _write_mapping_audit(mapping_rows, prefix)
    def cell(row, key):
        value = row.get(key, "")
        return f"{value:.3e}" if isinstance(value, float) else str(value)

    rows = "\n".join(
        "<tr>" + "".join(f"<td>{html.escape(cell(row, k))}</td>" for k in ("pathway", "set_size", "p_value", "adjusted_p_value")) + "</tr>"
        for row in results
    )
    meta = "\n".join(f"<li><b>{html.escape(str(k))}:</b> {html.escape(str(v))}</li>"
                     for k, v in metadata.items() if not isinstance(v, (dict, list)))
    mapping = metadata.get("id_mapping") or {}
    mapping_rows_html = "\n".join(
        f"<li><b>{html.escape(str(k))}:</b> {html.escape(str(v))}</li>" for k, v in mapping.items()
        if not isinstance(v, (dict, list)) and v is not None
    )
    for group in ("significant", "background", "ranked", "gene_sets"):
        block = mapping.get(group)
        if isinstance(block, dict):
            mapping_rows_html += (
                f"<li><b>{group}:</b> {block.get('input_ids')} input IDs, {block.get('mapped_ids')} mapped, "
                f"{block.get('unmapped')} unmapped, {block.get('one_to_many')} one-to-many, "
                f"{block.get('collapsed_to_existing_target')} collapsed</li>"
            )
    warnings = mapping.get("warnings") or []
    warning_html = "".join(f"<p class='warn'>Warning: {html.escape(str(w))}</p>" for w in warnings)
    document = f"""<!doctype html><html lang='en'><meta charset='utf-8'><title>Pathway enrichment report</title>
<style>body{{font:15px system-ui;max-width:1100px;margin:40px auto;padding:0 20px;color:#18202a}}table{{border-collapse:collapse;width:100%}}td,th{{border-bottom:1px solid #ddd;padding:8px;text-align:left}}code{{background:#f3f4f6;padding:2px 4px}}.warn{{background:#fff4e5;border-left:4px solid #d97706;padding:8px}}</style>
<h1>Pathway enrichment report</h1><h2>Analysis metadata</h2><ul>{meta}</ul>
<h2>Identifier mapping</h2>{warning_html}<ul>{mapping_rows_html}</ul>
<h2>Enriched gene sets</h2><table><thead><tr><th>Pathway</th><th>Set size</th><th>p-value</th><th>BH-adjusted p-value</th></tr></thead><tbody>{rows}</tbody></table>
<p><b>Interpretation:</b> enrichment is an association between the supplied gene list/ranking and gene sets. It does not establish causality, pathway activation, or a mechanism. Check organism, identifier mapping, tested-gene background, gene-set version and experimental design.</p></html>"""
    Path(html_path).write_text(document, encoding="utf-8")
    return paths
