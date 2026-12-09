"""Step 34: protein language-model embeddings (ESM-2) for every human protein in the atlas.

ESM-2 (Lin et al. 2023, Science 379:1123) is a transformer neural network trained on ~65 million protein sequences (UniRef50) to predict masked
amino acids. Its internal representation of a sequence (the 'embedding') encodes structure- and function-related properties (membrane segments,
disorder, signal peptides, domains) without any annotation. Here each canonical human sequence (UniProt UP000005640, current release; the 9 atlas proteins no longer in it are added by step 34b) is passed
through the pre-trained model esm2_t12_35M_UR50D (12 layers, 35 million parameters; weights downloaded unchanged from the authors), and the
final-layer per-residue vectors are averaged (mean pooling, start/end tokens excluded) into one 480-number vector per protein.
Sequences longer than 1,022 residues are split into consecutive 1,022-residue windows and the window means are averaged, weighted by length.
No training happens here; the embeddings are inputs for step 35 (neural migration model).

Run with the separate environment that has PyTorch and fair-esm:  tools/venv_nn/bin/python code/34_esm2_protein_embeddings.py
Outputs: results/34_esm2_embeddings/: embeddings_esm2_t12_35M_human.npy (float16, n x 480), accessions.txt, run_info.json
"""
import gzip, json, time, sys
from pathlib import Path
import numpy as np, torch, esm
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from common import REV
out = REV / "results/34_esm2_embeddings"; out.mkdir(parents=True, exist_ok=True)
MODEL = sys.argv[1] if len(sys.argv) > 1 else "esm2_t12_35M_UR50D"
torch.set_num_threads(int(sys.argv[2]) if len(sys.argv) > 2 else 32); torch.manual_seed(0)
seqs, acc = {}, None
with gzip.open(REV / "inputs/human_UP000005640_9606_current_release.fasta.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"): acc = line.split("|")[1]; seqs[acc] = []
        else: seqs[acc].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
model, alphabet = getattr(esm.pretrained, MODEL)(); model.eval(); conv = alphabet.get_batch_converter(); L = model.num_layers
W = 1022
chunks = []                                   # (accession, chunk index, sequence)
for a, s in seqs.items():
    s = "".join(c if c in "ACDEFGHIKLMNPQRSTVWY" else "X" for c in s.upper())
    for i in range(0, len(s), W): chunks.append((a, i // W, s[i:i + W]))
chunks.sort(key=lambda t: len(t[2]))
sums = {a: np.zeros(model.embed_dim, np.float64) for a in seqs}; lens = {a: 0 for a in seqs}
t0 = time.time(); TOK = 12000; i = 0; nb = 0
with torch.inference_mode():
    while i < len(chunks):
        j = i; mx = 0
        while j < len(chunks) and max(mx, len(chunks[j][2]) + 2) * (j - i + 1) <= TOK: mx = max(mx, len(chunks[j][2]) + 2); j += 1
        j = max(j, i + 1); batch = chunks[i:j]
        _, _, toks = conv([(f"{a}_{k}", s) for a, k, s in batch])
        rep = model(toks, repr_layers=[L])["representations"][L].numpy()
        for b, (a, k, s) in enumerate(batch):
            sums[a] += rep[b, 1:len(s) + 1].sum(0); lens[a] += len(s)
        i = j; nb += 1
        if nb % 200 == 0: print(f"{i}/{len(chunks)} chunks, {time.time() - t0:.0f} s", flush=True)
A = list(seqs); E = np.stack([sums[a] / max(lens[a], 1) for a in A]).astype(np.float16)
tag = MODEL.split("_UR50D")[0]
np.save(out / f"embeddings_{tag}_human.npy", E); (out / "accessions.txt").write_text("\n".join(A) + "\n")
(out / f"run_info_{tag}.json").write_text(json.dumps(dict(model=MODEL, esm_version=esm.__version__, torch=torch.__version__, n_proteins=len(A), dim=int(E.shape[1]),
    n_chunks=len(chunks), window=W, pooling="mean over residues of the final layer, length-weighted across windows", seconds=round(time.time() - t0)), indent=1))
print("done", E.shape, round(time.time() - t0), "s")
