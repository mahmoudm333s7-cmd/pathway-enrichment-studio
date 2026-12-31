"""Build the static web examples from the versioned synthetic panel inputs."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
data = {
    key: (EXAMPLES / filename).read_text(encoding="utf-8")
    for key, filename in {
        "significant": "panel_significant_symbols.txt",
        "background": "panel_background_symbols.txt",
        "ranked": "panel_ranked.tsv",
    }.items()
}
(ROOT / "public" / "example-data.json").write_text(
    json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
)
