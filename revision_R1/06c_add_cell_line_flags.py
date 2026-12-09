"""Step 6c: add the Cellosaurus 'problematic cell line' notes to the Explorer's cell-line metadata.

Notes on misidentified or contaminated lines (step 46) are attached to the Human Protein Atlas cell lines in
docs/explorer/data/celllines/meta.json (key 'problematic': {cell line name: note}). The Explorer's Sample check and
wb_check_claim.py read them and warn that a claim in such a line may reflect the identity of the cells rather than the blot."""
import sys, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import pandas as pd
from common import RES
from wbr_engine import GH
f = GH / "docs/explorer/data/celllines/meta.json"; meta = json.loads(f.read_text())
H = pd.read_csv(RES / "46_cell_line_contamination/hpa_cell_lines_cellosaurus.tsv", sep="\t").fillna("")
meta["problematic"] = {r.cell_line: (r.note[:300] + (" ..." if len(r.note) > 300 else "")) + f" [Cellosaurus {r.accession}]" for r in H[H.problematic].itertuples()}
meta["problematic_category"] = {r.cell_line: r.category for r in H[H.problematic].itertuples()}   # misidentified/contaminated, misclassified, retracted, other
meta["problematic_note"] = "Cellosaurus 'Problematic cell line' comments (misidentified, contaminated or partially contaminated stocks), downloaded 30 Nov 2026."
f.write_text(json.dumps(meta, separators=(",", ":"))); print(len(meta["problematic"]), "problematic lines added; lines in meta:", len(meta["lines"]),
      "; all names present:", all(k in meta["lines"] for k in meta["problematic"]))
