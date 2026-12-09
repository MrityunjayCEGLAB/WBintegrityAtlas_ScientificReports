"""Step 53c: ESM-2 embeddings for the non-human proteins that have a measured gel mass.

The embeddings let step 53b apply the deployed human migration model to these proteins (step 35: gradient boosting on 17 features
averaged with an MLP on the ESM-2 embedding + 17 features).

Same model (esm2_t12_35M_UR50D), pooling and 1,022-residue windows as step 34 (the code is copied from step 34, not imported).
Proteins: mouse accessions with an observed mass in inputs/observed_mw (PUMBA NIH3T3, ESBL mpkCCD, SWISS-2DPAGE) and yeast/other-species
SWISS-2DPAGE accessions that are in the atlas proteomes. Sequences: current UniProt mouse release (inputs/mouse_UP000000589_10090_current_release.fasta.gz)
and the atlas FASTA for yeast.
Run: tools/venv_nn/bin/python code/53c_esm2_embeddings_other_species.py [threads]
Outputs -> results/53_other_species_resources/esm2/ : embeddings_esm2_t12_35M_other_species.npy (float16), accessions_other_species.txt, run_info.json"""
import gzip, json, time, sys, csv
from pathlib import Path
import numpy as np, torch, esm
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import GH, REV   # repository and working folders (set in common.py)
out = REV / "results/53_other_species_resources/esm2"; out.mkdir(parents=True, exist_ok=True)
torch.set_num_threads(int(sys.argv[1]) if len(sys.argv) > 1 else 24); torch.manual_seed(0)


def read_fasta(path):
    s, a = {}, None
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"): a = line.split("|")[1]; s[a] = []
            elif a: s[a].append(line.strip())
    return {k: "".join(v) for k, v in s.items()}


mouse = read_fasta(REV / "inputs/mouse_UP000000589_10090_current_release.fasta.gz")
yeast = read_fasta(GH / "datasets_used/UP000002311_559292.fasta")
want = set()
with open(REV / "inputs/observed_mw/observed_mw_merged.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        a = r["uniprot_accession"]
        if r["species"] == "mouse" and a in mouse: want.add(("mouse", a))
with open(REV / "inputs/observed_mw/derived/swiss2dpage_spots.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["accession"] in yeast: want.add(("yeast", r["accession"]))
seqs = {a: (mouse if sp == "mouse" else yeast)[a] for sp, a in sorted(want)}
print(len(seqs), "proteins", flush=True)
model, alphabet = esm.pretrained.esm2_t12_35M_UR50D(); model.eval(); conv = alphabet.get_batch_converter(); L = model.num_layers
# split sequences into 1,022-residue windows; batches of similar length up to TOK tokens; mean over residues of the last layer
W = 1022; chunks = []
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
        if nb % 100 == 0: print(f"{i}/{len(chunks)} chunks, {time.time() - t0:.0f} s", flush=True)
A = list(seqs); E = np.stack([sums[a] / max(lens[a], 1) for a in A]).astype(np.float16)
np.save(out / "embeddings_esm2_t12_35M_other_species.npy", E); (out / "accessions_other_species.txt").write_text("\n".join(A) + "\n")
(out / "run_info.json").write_text(json.dumps(dict(model="esm2_t12_35M_UR50D", esm_version=esm.__version__, torch=torch.__version__, n_proteins=len(A),
    n_mouse=sum(1 for sp, _ in want if sp == "mouse"), n_yeast=sum(1 for sp, _ in want if sp == "yeast"), window=W, seconds=round(time.time() - t0)), indent=1))
print("done", E.shape, round(time.time() - t0), "s")
