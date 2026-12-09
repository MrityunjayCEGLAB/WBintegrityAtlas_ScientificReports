"""Step 6d: Human Protein Atlas tissue RNA consensus (Uhlén et al. 2015) for the Explorer and wb_check_claim.py.

Writes docs/explorer/data/tissues.json: tissue names and a base64 uint8 matrix (proteins x tissues, round(16*log2(nTPM+1)) capped at 255), in the protein order of
human.json / human_apparent.json. Used for an evidence-profile line (where the protein is expressed) and for tissue-weighted candidates in the CLI (--tissue)."""
import sys, json, base64, zipfile; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import REV
from wbr_engine import GH
H = json.loads((GH / "docs/explorer/data/human.json").read_text())["p"]
with zipfile.ZipFile(REV / "inputs/hpa_rna_tissue_consensus.tsv.zip") as z: T = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
gcol = "Gene name" if "Gene name" in T.columns else T.columns[1]
M = T.pivot_table(index=gcol, columns="Tissue", values="nTPM", aggfunc="max")
genes = [g.upper() for g in H["gene"]]; Mi = M.copy(); Mi.index = Mi.index.str.upper()
X = np.zeros((len(genes), M.shape[1]), np.uint8); present = np.zeros(len(genes), np.uint8)
for i, g in enumerate(genes):
    if g in Mi.index:
        v = Mi.loc[g].to_numpy(float); v = v if v.ndim == 1 else v[0]
        X[i] = np.clip(np.round(16 * np.log2(np.nan_to_num(v) + 1)), 0, 255).astype(np.uint8); present[i] = 1
out = dict(tissues=list(M.columns), n_proteins=len(genes), scale="uint8 = round(16*log2(nTPM+1))", source="Human Protein Atlas RNA tissue consensus (Uhlén et al. 2015)",
           present=base64.b64encode(present.tobytes()).decode(), data=base64.b64encode(X.tobytes()).decode())
(GH / "docs/explorer/data/tissues.json").write_text(json.dumps(out, separators=(",", ":"))); print(len(M.columns), "tissues;", int(present.sum()), "of", len(genes), "proteins with data")
