"""Step 73c: checks that every verbatim statement of the literature check of the sample check (literature_check_top40.tsv; 40 highest-scoring
flagged pairs of proteins with at least 1,000 PubMed articles in 26 widely used cell lines, documented claims excluded) occurs in the source text
saved for it in inputs/literature_sample_check/. Text is compared after removing XML tags, accents, case, spaces and punctuation, so that markup
such as citation links inside a sentence does not break the match; quotations shortened with an ellipsis are checked part by part.
Open-access full texts (JATS XML, CC or 'verbatim copying permitted' licences) and the Cellosaurus record are stored in the repository; PubMed
abstracts are not redistributed and are downloaded by inputs/literature_sample_check/fetch_sources.py from the URLs listed in SOURCES.md.
Output: results/73_sample_check_pairs/literature_quote_check.tsv (one row per statement: found / not found / no saved source / source not downloaded)
"""
import sys, re, html, unicodedata; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import pandas as pd
from common import RES, REV

SRC = REV / "inputs/literature_sample_check"
lit = RES.parent / "notes/sample_check_literature/literature_check_top40.tsv"
if not lit.exists(): lit = RES / "73_sample_check_pairs/literature_check_top40.tsv"
L = pd.read_csv(lit, sep="\t", dtype=str).fillna("")


def norm(s, xml=False):
    if xml: s = re.sub(r"<[^>]+>", "", s)
    return re.sub(r"[^a-z0-9]", "", unicodedata.normalize("NFKD", html.unescape(s)).lower())


rows = []
for _, r in L.iterrows():
    f = r.saved_file
    if not f or f.startswith("not saved") or not f.endswith((".xml", ".txt")):
        status = "no saved source (" + (f or "no statement") + ")"
    elif not (SRC / f).exists():
        status = "source not downloaded (run inputs/literature_sample_check/fetch_sources.py)"
    else:
        text = norm((SRC / f).read_text(encoding="utf-8", errors="ignore"), f.endswith(".xml"))
        parts = [norm(p) for p in re.split(r"\.\.\.|…|\[\.\.\.\]|\[…\]", r.verbatim_quote) if norm(p)]
        status = "found" if parts and all(p in text for p in parts) else "NOT FOUND"
    rows.append(dict(rank=r["rank"], gene=r.gene, cell_line=r.cell_line, classification=r.classification, pmid_or_pmcid=r.pmid_or_pmcid, saved_file=f, quote_check=status))
Q = pd.DataFrame(rows); Q.to_csv(RES / "73_sample_check_pairs/literature_quote_check.tsv", sep="\t", index=False)
print(Q.quote_check.str.replace(r" \(.*", "", regex=True).value_counts().to_string())
assert not (Q.quote_check == "NOT FOUND").any(), Q[Q.quote_check == "NOT FOUND"]
