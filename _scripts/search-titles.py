from pathlib import Path
import json

# Search public page titles without copying lab transcripts into the search index.
index = Path(__file__).resolve().parents[1] / "docs" / "search.json"
entries = json.loads(index.read_text(encoding="utf-8"))
pages = []
for entry in entries:
    if "#" in entry["href"]:
        continue
    pages.append({
        "objectID": entry["href"],
        "href": entry["href"],
        "title": entry["title"],
        "section": "",
        "text": entry["title"],
    })
index.write_text(json.dumps(pages, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
