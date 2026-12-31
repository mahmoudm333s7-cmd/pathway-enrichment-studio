# Changelog

## 0.4.1

- Include zero-overlap ORA sets in the BH testing family.
- Add hosted examples, method-specific controls, privacy guidance and documentation links.
- Return and download an analysis manifest with settings and SHA-256 fingerprints.

## 0.4.0

- Hosted web front end on Vercel (`public/index.html` + `api/enrich.py`): the same analysis package and the
  same bundled panel, exposed as one JSON function and a dependency-free page with the results table, a
  top-pathway bar chart and the identifier-mapping audit.
- Payload, size and work budgets in the function so a request cannot outlive it, with the same
  namespace-mismatch messages as the CLI.
- API tests for ORA, GSEA, the mismatch guard, the work budget and empty input.

## 0.3.0

- Streamlit web UI (`app.py`): upload a significant list or a ranked table, choose the bundled panel or
  your own GMT, set size limits, permutations and seed, run ORA or preranked GSEA, read the results table
  and a bar chart of the top gene sets.
- The UI surfaces the identifier-mapping audit and turns a namespace mismatch or zero overlap into a
  clear message instead of a traceback or an empty table. The CLI is unchanged.
- Deployment files for a Hugging Face Streamlit Space (`space/README.md`, `requirements.txt`) and
  instructions for both Hugging Face Spaces and Streamlit Community Cloud (`docs/deployment.md`).
- App smoke test, skipped when Streamlit is not installed.

## 0.2.0

- Explicit identifier mapping (`--id-map`, `--id-map-direction`) with per-identifier audit output and mapping provenance carried into every report.
- A namespace mismatch, or zero overlap between input and gene sets, now stops the run with an error instead of producing an empty result. Low overlap warns.
- Bundled Reactome v99 human panel (12 pathways) and an HGNC symbol-to-Ensembl map, both with recorded provenance and a rebuild script.
- Validation against GSEApy 1.3.2 written into the repository (`validation/`), with regenerable numbers.
- Nine new tests covering detection, one-to-many mapping, collision handling, the silent-zero guard and both CLIs on the bundled data (20 tests total).

## 0.1.0

- Initial release: hypergeometric ORA with a mandatory background, preranked GSEA with gene-set permutations, JSON/TSV/HTML outputs.
