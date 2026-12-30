"""Command line interface for ORA and preranked GSEA."""
from __future__ import annotations
import argparse
import json
import sys
from .gsea import run_gsea
from .ids import (DIRECTIONS, guard_namespaces, map_gene_sets, map_ids, map_ranked_rows,
                  read_id_map)
from .io import read_gene_list, read_gmt, read_ranked_table
from .ora import run_ora
from .report import write_outputs


def build_parser():
    parser = argparse.ArgumentParser(prog="pathway-enrichment-studio", description="Transparent ORA and preranked GSEA for gene-level results.")
    sub = parser.add_subparsers(dest="mode", required=True)
    ora = sub.add_parser("ora", help="over-representation analysis")
    ora.add_argument("--significant", required=True, help="one gene ID per line")
    ora.add_argument("--background", required=True, help="explicit tested/detected gene universe, one ID per line")
    gsea = sub.add_parser("gsea", help="preranked gene-set enrichment")
    gsea.add_argument("--ranked", required=True, help="TSV with gene_id and a signed statistic column")
    gsea.add_argument("--score-column", default="stat")
    gsea.add_argument("--permutations", type=int, default=1000)
    gsea.add_argument("--seed", type=int, default=1)
    gsea.add_argument("--weight", type=float, default=1.0)
    for command in (ora, gsea):
        command.add_argument("--gmt", required=True, help="GMT gene-set collection")
        command.add_argument("--min-size", type=int, default=5)
        command.add_argument("--max-size", type=int, default=500)
        command.add_argument("--organism", required=True, help="explicit organism, e.g. Homo sapiens")
        command.add_argument("--id-type", required=True, help="explicit ID type, e.g. Ensembl or Entrez")
        command.add_argument("--database-version", default="unspecified")
        command.add_argument("--id-map", help="TSV identifier map with from_id and to_id columns; required when the input and gene-set namespaces differ")
        command.add_argument("--id-map-direction", choices=DIRECTIONS, default="input-to-sets",
                             help="map the input identifiers into the gene-set namespace (default) or map the gene sets into the input namespace")
        command.add_argument("--warn-overlap-fraction", type=float, default=0.05,
                             help="warn when fewer than this fraction of input identifiers appear in the gene sets")
        command.add_argument("--out", default="out/enrichment")
    return parser


def _mapping_rows(ids, table, direction):
    rows = []
    for gene_id in sorted(ids):
        targets = table.targets(gene_id, direction)
        status = "unmapped" if not targets else ("one_to_many" if len(targets) > 1 else "mapped")
        rows.append({"input_id": gene_id, "mapped_ids": ",".join(targets), "status": status})
    return rows


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        sets = read_gmt(args.gmt)
        table = read_id_map(args.id_map) if args.id_map else None
        map_block = {"map_file": args.id_map, "map_direction": args.id_map_direction if table else None,
                     "map_source": (table.provenance.get("source") if table else None),
                     "map_version": (table.provenance.get("version") if table else None)}
        metadata = {"method": args.mode, "organism": args.organism, "identifier_type": args.id_type,
                    "gene_set_database_version": args.database_version, "gene_set_file": args.gmt,
                    "min_gene_set_size": args.min_size, "max_gene_set_size": args.max_size}
        mapping_rows = None
        if args.mode == "ora":
            significant, background = read_gene_list(args.significant), read_gene_list(args.background)
            if table and args.id_map_direction == "input-to-sets":
                original = set(significant) | set(background)
                significant, sig_audit = map_ids(significant, table)
                background, bg_audit = map_ids(background, table)
                significant, background = set(significant), set(background)
                map_block.update({"significant": sig_audit, "background": bg_audit})
                mapping_rows = _mapping_rows(original, table, "input-to-sets")
            elif table:
                sets, set_audit = map_gene_sets(sets, table)
                map_block.update({"gene_sets": set_audit})
            namespace = guard_namespaces(background, sets, mapping_applied=bool(table),
                                         warn_fraction=args.warn_overlap_fraction)
            results = run_ora(significant, background, sets, args.min_size, args.max_size)
            metadata.update({"significant_genes_input": len(significant), "background_genes_input": len(background),
                             "background_policy": "explicit user-supplied universe; significant genes must be a subset"})
        else:
            ranked = read_ranked_table(args.ranked, args.score_column)
            if table and args.id_map_direction == "input-to-sets":
                original = [gene for gene, _ in ranked]
                ranked, ranked_audit = map_ranked_rows(ranked, table)
                map_block.update({"ranked": ranked_audit})
                mapping_rows = _mapping_rows(set(original), table, "input-to-sets")
            elif table:
                sets, set_audit = map_gene_sets(sets, table)
                map_block.update({"gene_sets": set_audit})
            namespace = guard_namespaces([gene for gene, _ in ranked], sets, mapping_applied=bool(table),
                                         warn_fraction=args.warn_overlap_fraction)
            results = run_gsea(ranked, sets, args.permutations, args.seed, args.weight, args.min_size, args.max_size)
            metadata.update({"ranked_genes": len(ranked), "ranking_metric": args.score_column,
                             "permutations": args.permutations, "seed": args.seed, "weight": args.weight,
                             "permutation_type": "gene_set; does not preserve gene-gene correlation"})
        map_block.update(namespace)
        metadata["id_mapping"] = map_block
        for warning in namespace["warnings"]:
            print(f"warning: {warning}", file=sys.stderr)
        paths = write_outputs(results, args.out, metadata, mapping_rows=mapping_rows)
        summary = {"tested_gene_sets": len(results), "outputs": paths}
        if table:
            summary["id_mapping"] = {"direction": map_block["map_direction"],
                                     "overlap_with_gene_sets": namespace["overlap_with_gene_sets"],
                                     "overlap_fraction": namespace["overlap_fraction"],
                                     "warnings": namespace["warnings"]}
        print(json.dumps(summary, indent=2))
        return 0
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
