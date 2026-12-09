"""Step 34b: ESM-2 embeddings for the 9 atlas proteins (UniProt release 2026_02) that are no longer in the current UniProt release used in step 34.
Sequences: inputs/esm_missing_sequences/atlas_release_sequences_missing_from_current.fasta (UniSave entry versions matching the atlas length; see SOURCE.md).
Same model, pooling and windows as step 34. Outputs: results/34_esm2_embeddings/embeddings_<tag>_atlas_extra.npy, accessions_atlas_extra.txt
Run: tools/venv_nn/bin/python code/34b_esm2_atlas_only_proteins.py
"""
import sys
from pathlib import Path
import numpy as np, torch, esm
sys.path.insert(0, str(Path(__file__).resolve().parent)); from common import REV; out = REV / "results/34_esm2_embeddings"
MODEL = sys.argv[1] if len(sys.argv) > 1 else "esm2_t12_35M_UR50D"; torch.set_num_threads(8)
recs = [r for r in (REV / "inputs/esm_missing_sequences/atlas_release_sequences_missing_from_current.fasta").read_text().split(">") if r.strip()]
seqs = {r.split()[0]: "".join(r.split("\n")[1:]).strip() for r in recs}
model, alphabet = getattr(esm.pretrained, MODEL)(); model.eval(); conv = alphabet.get_batch_converter(); L = model.num_layers; W = 1022
E = []
with torch.inference_mode():
    for a, s in seqs.items():
        s = "".join(c if c in "ACDEFGHIKLMNPQRSTVWY" else "X" for c in s.upper()); tot = np.zeros(model.embed_dim); n = 0
        for i in range(0, len(s), W):
            c = s[i:i + W]; _, _, toks = conv([(a, c)]); rep = model(toks, repr_layers=[L])["representations"][L].numpy()
            tot += rep[0, 1:len(c) + 1].sum(0); n += len(c)
        E.append(tot / n)
tag = MODEL.split("_UR50D")[0]
np.save(out / f"embeddings_{tag}_atlas_extra.npy", np.stack(E).astype(np.float16)); (out / "accessions_atlas_extra.txt").write_text("\n".join(seqs) + "\n")
print("done", len(E))
