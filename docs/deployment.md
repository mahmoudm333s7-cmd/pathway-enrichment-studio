# Deploying the web UI

## Vercel (live)

The hosted version runs at **https://pathway-enrichment-studio.vercel.app** on Vercel's free Hobby tier.

It is a second front end, not a replacement: a static page in `public/index.html` plus one Python function
in `api/enrich.py`, both driven by the same `pathway_enrichment_studio` package and the same bundled panel
as the CLI and the Streamlit app. There is no database, no secret and no build step beyond Vercel's Python
builder; `vercel.json` wires the function and the static page together and vendors `data/` and the package
into the function bundle.

Redeploy after changes:

```bash
npm install vercel            # or use npx
vercel deploy --prod --yes    # from the repository root
```

Hosted limits, enforced in `api/enrich.py` so a request cannot outlive the function: 2 MB request body,
50,000 identifiers per list, 5,000 ranked genes, 2,000 permutations, and a work budget of 80 million
(genes x permutations x gene sets), which is about 16 seconds at the measured speed. A 1,000-permutation
GSEA on the bundled panel takes about 3-7 seconds. Genome-scale runs belong on the command line.

The function returns the same messages as the CLI; the page rewrites the one CLI flag name so the advice
reads as UI instructions.

The app is one file, `app.py`, at the repository root. It imports the analysis package from the same
repository and reads the bundled panel from `data/`, so nothing needs installing beyond the web
dependencies in `requirements.txt`. It needs no API keys, no database and no secrets.

## Hugging Face Spaces (recommended)

Free CPU Basic is enough (2 vCPU, 16 GB RAM); the app sleeps after a period of inactivity and wakes on
the first request, which takes about half a minute.

1. Create a free account on huggingface.co.
2. **New Space**: name `pathway-enrichment-studio`, SDK **Streamlit**, hardware **CPU basic (free)**,
   visibility **public**.
3. Upload the repository contents to the Space (the web uploader accepts drag and drop, or connect the
   GitHub repo). Two files decide how the Space runs:
   - `README.md` at the Space root must carry the frontmatter. Use `space/README.md` from this repo as
     the Space's README (it already says `sdk: streamlit` and `app_file: app.py`). If you would rather
     keep this project's README on GitHub, create the Space and leave the README that Hugging Face
     generates for you; it has the same two settings.
   - `requirements.txt` at the root is installed by the Space builder.
4. The Space builds and serves at `https://huggingface.co/spaces/<user>/pathway-enrichment-studio`.

**What an automated deploy would need:** a Hugging Face access token with the `write` role
(Settings → Access Tokens → New token), then:

```bash
pip install -U huggingface_hub
hf auth login                      # paste the token
hf upload <user>/pathway-enrichment-studio . --repo-type space --exclude ".git/*"
```

The token is only needed for a push from the command line. Creating the Space and uploading through the
web UI needs no token.

## Streamlit Community Cloud

The same files work unchanged, straight from the GitHub repository:

1. Sign in to share.streamlit.io with GitHub (no separate password, no token to copy).
2. **New app** → repository `mahmoudm333s7-cmd/pathway-enrichment-studio`, branch `main`,
   main file path `app.py`.
3. Deploy. Streamlit installs `requirements.txt` and runs `app.py`; there are no secrets to add.

Differences that matter: Streamlit Cloud gives one app 1 GB of RAM and puts it to sleep after about 12
hours of inactivity, while Hugging Face Spaces gives 16 GB and a longer idle window. Both are free for
public apps. The repository must be public for Streamlit Cloud to read it.

## Local

```bash
python -m pip install -r requirements.txt
streamlit run app.py
```

## Notes

- The app runs the same functions as the CLI, so an analysis and its identifier-mapping audit match the
  command-line result for the same inputs.
- Both hosts run the app from the repository root; keep `data/` and `pathway_enrichment_studio/` next to
  `app.py`. If the app is launched from a subdirectory, it looks one level up for `data/`.
- Nothing in the app writes to disk outside a temporary directory, and nothing is retained between
  visitors.
