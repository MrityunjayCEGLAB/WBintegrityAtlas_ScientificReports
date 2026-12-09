"""Downloads the sources of the literature check of the sample check that are not stored in the repository (PubMed abstracts), or all sources
with --all, from the URLs listed in SOURCES.md (NCBI E-utilities, Europe PMC REST API, Cellosaurus). Files already present are kept.
NCBI asks for no more than three requests per second without an API key, so requests are spaced by 0.4 s.
Usage: python fetch_sources.py [--all]
Then run 73c_verify_literature_quotes.py to check every quoted statement against its source."""
import re, sys, time, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = re.findall(r"^\| (\S+\.(?:xml|txt)) \| (https?://\S+) \|", (HERE / "SOURCES.md").read_text(encoding="utf-8"), flags=re.M)
todo = [(f, u) for f, u in rows if "--all" in sys.argv or not (HERE / f).exists()]
print(f"{len(rows)} sources listed, {len(todo)} to download")
for f, u in todo:
    req = urllib.request.Request(u, headers={"User-Agent": "WBintegrityAtlas-literature-check/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r: (HERE / f).write_bytes(r.read())
    print("saved", f); time.sleep(0.4)
