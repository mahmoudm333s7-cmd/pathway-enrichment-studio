---
title: Pathway Enrichment Studio
emoji: 🧬
colorFrom: indigo
colorTo: blue
sdk: streamlit
sdk_version: 1.65.0
app_file: app.py
pinned: false
license: mit
short_description: ORA and preranked GSEA with audited identifier mapping
---

# Pathway Enrichment Studio

Over-representation analysis and preranked GSEA for gene-level results, with an explicit,
audited identifier mapping. A namespace mismatch stops the analysis with a clear message
instead of returning an empty table.

Source and CLI: https://github.com/mahmoudm333s7-cmd/pathway-enrichment-studio

Try it with the bundled Reactome v99 panel and the demo inputs in `examples/`, or upload
your own significant list, background, ranked table and GMT.

The numbers this app produces are associations between a gene list and gene sets. They are
not evidence of pathway activation, causality or mechanism, and the bundled demo inputs are
synthetic selections over a real panel.
