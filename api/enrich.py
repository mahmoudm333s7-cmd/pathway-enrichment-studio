"""Serverless JSON API for the Pathway Enrichment Studio web front end.

Deployed on Vercel as `api/enrich.py` (@vercel/python). It calls exactly the
same library functions as the CLI and the Streamlit app, so an analysis run
here and the same analysis run from the command line agree.

POST /api/enrich with JSON:
  {"method": "ora" | "gsea",
   "significant": "...", "background": "...",      # ORA, one ID per line
   "ranked": "...", "score_column": "stat",        # GSEA, TSV
   "gmt": "..." | null,                            # null -> bundled Reactome panel
   "map_mode": "bundled" | "none" | "custom", "id_map": "..." ,
   "direction": "input-to-sets" | "sets-to-input",
   "min_size": 5, "max_size": 500, "permutations": 1000, "seed": 7}

Every analysis error (including a namespace mismatch or zero overlap) comes
back as HTTP 400 with {"error": "<same message the CLI prints>"}.
"""
from __future__ import annotations

import hashlib
import json
import sys
import tempfile
from http.server import BaseHTTPRequestHandler
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pathway_enrichment_studio.gsea import run_gsea  # noqa: E402
from pathway_enrichment_studio import __version__  # noqa: E402
from pathway_enrichment_studio.ids import (DIRECTIONS, guard_namespaces, map_gene_sets,  # noqa: E402
                                           map_ids, map_ranked_rows, read_id_map)
from pathway_enrichment_studio.io import read_gene_list, read_gmt, read_ranked_table  # noqa: E402
from pathway_enrichment_studio.ora import run_ora  # noqa: E402

BUNDLED_GMT = ROOT / "data" / "reactome_v99_human_panel.gmt"
BUNDLED_MAP = ROOT / "data" / "id_map_symbol_to_ensembl.tsv"

MAX_BODY_BYTES = 2_000_000
MAX_IDS = 50_000
MAX_RANKED = 5_000
MAX_PERMUTATIONS = 2_000
# Work budget: genes x permutations x gene sets. The implementation runs at
# roughly 5 million of these per second, so 80 million keeps a request near
# 16 s, inside the function's 30 s limit on the free tier.
MAX_WORK = 80_000_000


class BadRequest(Exception):
    pass


def _ids_from_text(text: str, label: str) -> set[str]:
    values = {line.strip() for line in (text or "").splitlines()
              if line.strip() and not line.lstrip().startswith("#")}
    if not values:
        raise BadRequest(f"{label} is empty")
    if len(values) > MAX_IDS:
        raise BadRequest(f"{label} has {len(values)} identifiers; the limit is {MAX_IDS}")
    return values


def _write(directory: Path, name: str, text: str) -> str:
    path = directory / name
    path.write_text(text, encoding="utf-8")
    return str(path)


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _analysis_manifest(payload: dict, method: str, direction: str, map_mode: str,
                       min_size: int, max_size: int, permutations: int, seed: int) -> dict:
    """Record effective settings and input hashes without returning raw inputs."""
    settings = {"method": method, "min_size": min_size, "max_size": max_size,
                "map_mode": map_mode, "mapping_direction": direction if map_mode != "none" else None}
    if method == "gsea":
        settings.update({"score_column": (payload.get("score_column") or "stat").strip() or "stat",
                         "permutations": permutations, "seed": seed, "weight": 1.0,
                         "permutation_type": "gene_set"})
    else:
        settings["multiple_testing"] = "Benjamini-Hochberg across all size-eligible gene sets"
    inputs = {}
    for key in (("significant", "background") if method == "ora" else ("ranked",)):
        inputs[key] = _sha256((payload.get(key) or "").encode("utf-8"))
    gmt = (payload.get("gmt") or "").strip()
    settings["gene_sets"] = "custom" if gmt else "bundled Reactome v99 panel"
    inputs["gmt"] = _sha256(gmt.encode("utf-8") if gmt else BUNDLED_GMT.read_bytes())
    if map_mode == "bundled":
        inputs["id_map"] = _sha256(BUNDLED_MAP.read_bytes())
    elif map_mode == "custom":
        inputs["id_map"] = _sha256((payload.get("id_map") or "").encode("utf-8"))
    manifest = {"software_version": __version__, "settings": settings, "input_sha256": inputs}
    canonical = json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode("utf-8")
    manifest["analysis_sha256"] = _sha256(canonical)
    return manifest


def analyse(payload: dict) -> dict:
    method = (payload.get("method") or "ora").lower()
    if method not in ("ora", "gsea"):
        raise BadRequest("method must be 'ora' or 'gsea'")
    direction = payload.get("direction") or "input-to-sets"
    if direction not in DIRECTIONS:
        raise BadRequest("direction must be 'input-to-sets' or 'sets-to-input'")
    map_mode = payload.get("map_mode") or "bundled"
    if map_mode not in ("bundled", "none", "custom"):
        raise BadRequest("map_mode must be 'bundled', 'none' or 'custom'")
    if map_mode == "custom" and not (payload.get("id_map") or "").strip():
        raise BadRequest("map_mode is 'custom' but no map file was supplied")

    try:
        min_size = int(payload.get("min_size", 5))
        max_size = int(payload.get("max_size", 500))
        permutations = int(payload.get("permutations", 1000))
        seed = int(payload.get("seed", 7))
    except (TypeError, ValueError) as error:
        raise BadRequest(f"numeric parameter is not a number: {error}") from error
    if not (1 <= min_size <= max_size):
        raise BadRequest("gene-set size limits must satisfy 1 <= min <= max")
    if not (1 <= permutations <= MAX_PERMUTATIONS):
        raise BadRequest(f"permutations must be between 1 and {MAX_PERMUTATIONS}")

    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        gmt_text = (payload.get("gmt") or "").strip()
        gmt_path = _write(directory, "sets.gmt", gmt_text) if gmt_text else str(BUNDLED_GMT)
        gene_sets = read_gmt(gmt_path)
        if len(gene_sets) > 5000:
            raise BadRequest(f"{len(gene_sets)} gene sets supplied; the limit is 5000")

        table = None
        if map_mode == "bundled":
            table = read_id_map(str(BUNDLED_MAP))
        elif map_mode == "custom":
            table = read_id_map(_write(directory, "map.tsv", payload.get("id_map") or ""))

        blocks: dict = {}
        detail: list[dict] = []
        if method == "ora":
            significant = _ids_from_text(payload.get("significant"), "significant gene list")
            background = _ids_from_text(payload.get("background"), "background gene list")
            if table and direction == "input-to-sets":
                original = sorted(significant | background)
                significant, blocks["significant"] = map_ids(significant, table)
                background, blocks["background"] = map_ids(background, table)
                significant, background = set(significant), set(background)
                detail = _detail(original, table, direction)
            elif table:
                gene_sets, blocks["gene_sets"] = map_gene_sets(gene_sets, table)
            namespace = guard_namespaces(background, gene_sets, mapping_applied=bool(table))
            results = run_ora(significant, background, gene_sets, min_size, max_size)
        else:
            ranked_text = payload.get("ranked") or ""
            if not ranked_text.strip():
                raise BadRequest("ranked table is empty")
            score_column = (payload.get("score_column") or "stat").strip() or "stat"
            ranked = read_ranked_table(_write(directory, "ranked.tsv", ranked_text), score_column)
            if len(ranked) > MAX_RANKED:
                raise BadRequest(f"ranked table has {len(ranked)} genes; the limit is {MAX_RANKED}")
            work = len(ranked) * permutations * max(1, len(gene_sets))
            if work > MAX_WORK:
                raise BadRequest(
                    f"this run needs about {work / 1e6:.0f} million (genes x permutations x gene sets) and the "
                    f"limit is {MAX_WORK / 1e6:.0f} million. Lower the permutation count or use fewer gene sets, "
                    "or run the CLI for a full-size analysis.")
            if table and direction == "input-to-sets":
                original = [gene for gene, _ in ranked]
                ranked, blocks["ranked"] = map_ranked_rows(ranked, table)
                detail = _detail(original, table, direction)
            elif table:
                gene_sets, blocks["gene_sets"] = map_gene_sets(gene_sets, table)
            namespace = guard_namespaces([gene for gene, _ in ranked], gene_sets, mapping_applied=bool(table))
            results = run_gsea(ranked, gene_sets, permutations, seed, 1.0, min_size, max_size)

    return {
        "method": method,
        "count": len(results),
        "results": results,
        "analysis": _analysis_manifest(payload, method, direction, map_mode, min_size, max_size, permutations, seed),
        "mapping": {
            "applied": bool(table),
            "mode": map_mode,
            "direction": direction if table else None,
            "source": (table.provenance.get("source") if table else None),
            "version": (table.provenance.get("version") if table else None),
            "groups": blocks,
            "input_id_type": namespace["input_id_type"],
            "gene_set_id_type": namespace["gene_set_id_type"],
            "overlap_with_gene_sets": namespace["overlap_with_gene_sets"],
            "overlap_fraction": namespace["overlap_fraction"],
            "warnings": namespace["warnings"],
            "detail": detail[:2000],
            "detail_total": len(detail),
        },
    }


def _detail(ids, table, direction) -> list[dict]:
    rows = []
    for gene_id in sorted(set(ids)):
        targets = table.targets(gene_id, direction)
        status = "unmapped" if not targets else ("one_to_many" if len(targets) > 1 else "mapped")
        rows.append({"input_id": gene_id, "mapped_ids": ", ".join(targets), "status": status})
    return rows


class handler(BaseHTTPRequestHandler):  # noqa: N801 - Vercel's required entry point name
    def _send(self, status: int, payload: dict) -> None:
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_POST(self) -> None:  # noqa: N802
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            length = 0
        if length <= 0:
            self._send(400, {"error": "empty request body"})
            return
        if length > MAX_BODY_BYTES:
            self._send(413, {"error": f"request body is {length} bytes; the limit is {MAX_BODY_BYTES}"})
            return
        try:
            payload = json.loads(self.rfile.read(length).decode("utf-8"))
            if not isinstance(payload, dict):
                raise BadRequest("request body must be a JSON object")
            self._send(200, analyse(payload))
        except BadRequest as error:
            self._send(400, {"error": str(error)})
        except ValueError as error:
            self._send(400, {"error": str(error)})
        except OSError as error:
            self._send(400, {"error": f"could not read an input: {error}"})
        except Exception as error:  # keep the response shape stable for the UI
            self._send(500, {"error": f"unexpected failure: {type(error).__name__}: {error}"})

    def do_GET(self) -> None:  # noqa: N802
        self._send(200, {"service": "pathway-enrichment-studio", "method": "POST /api/enrich"})
