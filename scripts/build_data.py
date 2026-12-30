"""Rebuild the bundled Reactome panel, identifier map and demo inputs.

The repository ships a small, real slice of Reactome (a fixed panel of human
pathways, Ensembl gene IDs) plus a symbol -> Ensembl map for those genes taken
from the HGNC complete set. Everything here is reproducible: download the two
public files named in data/manifest.json, then run

    python scripts/build_data.py --reactome <Ensembl2Reactome_All_Levels.txt> \
        --hgnc <hgnc_complete_set.txt>

Demo inputs are synthetic selections over the real panel; they exist to
exercise the tool and the mapping path, not to report biology.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import random
from pathlib import Path

PANEL = [
    "Apoptosis",
    "DNA Repair",
    "Cell Cycle Checkpoints",
    "Autophagy",
    "Respiratory electron transport",
    "Cellular Senescence",
    "Glycolysis",
    "Detoxification of Reactive Oxygen Species",
    "p53-Dependent G1/S DNA damage checkpoint",
    "Cellular response to hypoxia",
    "Base-Excision Repair, AP Site Formation",
    "Interleukin-10 signaling",
]
REACTOME_URL = "https://reactome.org/download/current/Ensembl2Reactome_All_Levels.txt"
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
ROOT = Path(__file__).resolve().parents[1]


def read_reactome(path: Path, version: str):
    sets: dict[str, set[str]] = {}
    stable: dict[str, str] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6 or fields[5] != "Homo sapiens" or not fields[0].startswith("ENSG"):
                continue
            gene, stable_id, _url, name = fields[0], fields[1], fields[2], fields[3]
            if name not in PANEL:
                continue
            sets.setdefault(name, set()).add(gene)
            stable[name] = stable_id
    missing = [name for name in PANEL if name not in sets]
    if missing:
        raise SystemExit(f"pathways not found in Reactome {version}: {missing}")
    return sets, stable


def read_hgnc(path: Path, wanted: set[str]) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        symbol_col = header.index("symbol")
        ensembl_col = header.index("ensembl_gene_id")
        status_col = header.index("status")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= max(symbol_col, ensembl_col, status_col):
                continue
            if fields[status_col] != "Approved":
                continue
            ensembl = fields[ensembl_col].strip()
            symbol = fields[symbol_col].strip()
            if ensembl in wanted and symbol:
                mapping.setdefault(ensembl, symbol)
    return mapping


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reactome", required=True)
    parser.add_argument("--hgnc", required=True)
    parser.add_argument("--reactome-version", default="99")
    parser.add_argument("--built", default=dt.date.today().isoformat())
    args = parser.parse_args()

    sets, stable = read_reactome(Path(args.reactome), args.reactome_version)
    panel_genes = set().union(*sets.values())
    ensembl_to_symbol = read_hgnc(Path(args.hgnc), panel_genes)
    unmapped = panel_genes - set(ensembl_to_symbol)
    data_dir = ROOT / "data"
    data_dir.mkdir(exist_ok=True)

    gmt_path = data_dir / f"reactome_v{args.reactome_version}_human_panel.gmt"
    with open(gmt_path, "w", encoding="utf-8", newline="") as handle:
        for name in PANEL:
            description = f"Reactome v{args.reactome_version} {stable[name]}"
            handle.write("\t".join([name, description] + sorted(sets[name])) + "\n")

    map_path = data_dir / "id_map_symbol_to_ensembl.tsv"
    pairs = sorted((symbol, ensembl) for ensembl, symbol in ensembl_to_symbol.items())
    with open(map_path, "w", encoding="utf-8", newline="") as handle:
        handle.write("# source: HGNC complete set (symbol -> Ensembl gene ID)\n")
        handle.write(f"# version: HGNC download {args.built}\n")
        handle.write(f"# url: {HGNC_URL}\n")
        handle.write(f"# built: {args.built} by scripts/build_data.py\n")
        handle.write("# scope: genes in data/%s only\n" % gmt_path.name)
        handle.write("from_id\tto_id\n")
        for symbol, ensembl in pairs:
            handle.write(f"{symbol}\t{ensembl}\n")

    symbols = sorted(set(ensembl_to_symbol.values()))
    rng = random.Random(20261229)
    hypoxia = sorted(ensembl_to_symbol[g] for g in sets["Cellular response to hypoxia"] if g in ensembl_to_symbol)
    glycolysis = sorted(ensembl_to_symbol[g] for g in sets["Glycolysis"] if g in ensembl_to_symbol)
    others = [s for s in symbols if s not in set(hypoxia) | set(glycolysis)]
    significant = sorted(set(rng.sample(hypoxia, 40)) | set(rng.sample(glycolysis, 25)) | set(rng.sample(others, 15)))
    (ROOT / "examples" / "panel_background_symbols.txt").write_text("\n".join(symbols) + "\n", encoding="utf-8")
    (ROOT / "examples" / "panel_significant_symbols.txt").write_text("\n".join(significant) + "\n", encoding="utf-8")

    hypoxia_set = set(hypoxia)
    ranked = []
    for symbol in symbols:
        base = (int(hashlib.sha256(symbol.encode()).hexdigest()[:8], 16) / 0xFFFFFFFF) * 4 - 2
        score = base + (1.8 if symbol in hypoxia_set else 0.0)
        ranked.append((symbol, round(score, 6)))
    ranked.sort(key=lambda item: (-item[1], item[0]))
    with open(ROOT / "examples" / "panel_ranked.tsv", "w", encoding="utf-8", newline="") as handle:
        handle.write("gene_id\tstat\n")
        for symbol, score in ranked:
            handle.write(f"{symbol}\t{score}\n")

    manifest = {
        "gene_sets": {
            "file": f"data/{gmt_path.name}",
            "source": "Reactome",
            "url": REACTOME_URL,
            "version": f"Reactome v{args.reactome_version}",
            "built": args.built,
            "pathways": len(PANEL),
            "genes": len(panel_genes),
            "license": "Reactome data is released under CC0; see reactome.org/license",
            "notes": "Human (Homo sapiens) rows only, all pathway levels, Ensembl gene IDs only (ENST/ENSP rows dropped), without version suffixes.",
        },
        "id_map": {
            "file": "data/id_map_symbol_to_ensembl.tsv",
            "source": "HGNC complete set",
            "url": HGNC_URL,
            "version": f"HGNC download {args.built}",
            "built": args.built,
            "rows": len(pairs),
            "notes": "Approved symbols only, restricted to genes present in the bundled panel; many-to-many rows are kept.",
        },
        "demo_inputs": {
            "files": ["examples/panel_background_symbols.txt", "examples/panel_significant_symbols.txt",
                      "examples/panel_ranked.tsv"],
            "notes": "Synthetic selections over the real panel (seed 20261229). They exercise the tool and the "
                     "mapping path; they are not a biological result.",
        },
        "unmapped_panel_genes": len(unmapped),
    }
    (data_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"gmt": str(gmt_path), "pathways": len(PANEL), "genes": len(panel_genes),
                      "mapped_symbols": len(pairs), "unmapped_panel_genes": len(unmapped),
                      "significant": len(significant), "background": len(symbols)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
