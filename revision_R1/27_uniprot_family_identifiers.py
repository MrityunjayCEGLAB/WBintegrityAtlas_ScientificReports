"""Step 27: family tags from curated UniProt family identifiers instead of text patterns.
UniProt's curated protein-family classification ('Protein families' field, i.e. the 'Belongs to the ... family' annotation; downloaded from the UniProt
REST API for proteome UP000005640, release 2026_04; inputs/uniprot_families/) is used to define each audit-relevant family:
  core members  = proteins whose gene symbol matches the symbol part of the whole-word family pattern (step 21; no free-text matching),
  family labels = the UniProt family strings carried by those core members,
  tagged        = every human atlas protein whose UniProt family string is one of those labels (plus the core members themselves).
Text in protein names is therefore never used. The bin table, scores and classes are recomputed with these tags (markers and signalling unchanged)
and compared with the released tags and the word-boundary tags. The released configuration is left as it is.
Outputs: results/27_uniprot_families/
"""
import sys, re, gzip; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
import importlib.util
out = RES / "27_uniprot_families"; out.mkdir(parents=True, exist_ok=True)
spec = importlib.util.spec_from_file_location("s21src", Path(__file__).parent / "21_family_patterns_whole_word.py")
src = open(Path(__file__).parent / "21_family_patterns_whole_word.py").read()
FIX = eval(src[src.index("FIX = {") + 6: src.index("}\nassert") + 1])          # whole-word patterns of step 21 (read from the script, not re-run)
SYMRE = {f: re.compile(r.split("|\\b")[0], re.I) if r.startswith("^") else None for f, r in FIX.items()}   # symbol part only (anchored at start)
U = pd.read_csv(REV / "inputs/uniprot_families/human_UP000005640_families.tsv.gz", sep="\t", dtype=str).fillna("")
fam_of = dict(zip(U.Entry, U["Protein families"]))
df = load_atlas("human"); acc = df.accession.astype(str) if "accession" in df else df.iloc[:, 0].astype(str)
ufam = acc.map(lambda a: fam_of.get(a.split("-")[0], "")); sym = df.gene_primary.fillna("").astype(str)
newfam, rows = [[] for _ in range(len(df))], []
REL = pd.read_csv(GH / "configs/human_family_patterns.tsv", sep="\t")
text = sym + " " + df.protein_name.fillna("").astype(str)
for f in FIX:
    core = sym.str.contains(SYMRE[f]) if SYMRE[f] is not None else pd.Series(False, index=df.index)
    labels = sorted(set(ufam[core]) - {""})
    tag = core | ufam.isin(labels)
    for i in np.where(tag)[0]: newfam[i].append(f)
    rel = text.str.contains(re.compile(REL.set_index("family").regex[f], re.I)); wb = text.str.contains(re.compile(FIX[f], re.I))
    rows.append(dict(family=f, core_members_by_symbol=int(core.sum()), uniprot_family_labels=" | ".join(labels)[:400], n_labels=len(labels),
                     tagged_uniprot=int(tag.sum()), tagged_wordboundary=int(wb.sum()), tagged_released=int(rel.sum()),
                     overlap_uniprot_wordboundary=int((tag & wb).sum()), only_uniprot_examples="; ".join(sym[tag & ~wb].head(6))))
T = pd.DataFrame(rows); T.to_csv(out / "family_tags_by_source.tsv", sep="\t", index=False)
d2 = df.copy(); d2["families"] = ["; ".join(sorted(set(x))) for x in newfam]
t0, _ = bin_table(df); s0 = score(t0); c0 = classify(s0); t1, _ = bin_table(d2); s1 = score(t1); c1 = classify(s1)
wbt = pd.read_csv(RES / "21_family_patterns/bin_table_corrected_families.tsv", sep="\t")
b = np.floor(df.mw_kda / 2).astype(int); m0 = dict(zip(t0.bin, c0)); m1 = dict(zip(t1.bin, c1)); hi0, hi1 = set(t0.start[c0 == "high"]), set(t1.start[c1 == "high"])
S = dict(uniprot_release="2026_04 (atlas built from 2026_02; accessions matched)", pct_atlas_proteins_with_uniprot_family=100 * float((ufam != "").mean()),
         proteins_tagged_released=int((df.families.fillna("") != "").sum()), proteins_tagged_uniprot=int((d2.families != "").sum()),
         spearman_bin_scores_vs_released=float(spearmanr(s0, s1)[0]), spearman_bin_scores_vs_wordboundary=float(spearmanr(wbt.score, s1)[0]),
         bins_changing_class_vs_released=int((c0 != c1).sum()), n_bins=len(c0), jaccard_high_bins=len(hi0 & hi1) / len(hi0 | hi1),
         high_bins_released=len(hi0), high_bins_uniprot=len(hi1), top_bin_released=f"{t0.start[np.argmax(s0)]:.0f}-{t0.end[np.argmax(s0)]:.0f}",
         top_bin_uniprot=f"{t1.start[np.argmax(s1)]:.0f}-{t1.end[np.argmax(s1)]:.0f}",
         pct_proteins_high_released=100 * float(np.mean([m0[x] == "high" for x in b])), pct_proteins_high_uniprot=100 * float(np.mean([m1[x] == "high" for x in b])),
         max_F_released=int(t0.F.max()), max_F_uniprot=int(t1.F.max()))
S["proteins_tagged_wordboundary"] = int(pd.read_csv(RES / "21_family_patterns/effect_on_scores.tsv", sep="\t", index_col=0).loc["proteins_with_any_family_corrected", "value"])
pd.DataFrame([S]).T.rename(columns={0: "value"}).to_csv(out / "effect_on_scores.tsv", sep="\t")
t1.assign(score=s1, cls=c1, cls_released=c0).to_csv(out / "bin_table_uniprot_families.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(T.drop(columns=["uniprot_family_labels"]).to_string()); [print(f"{k}: {v}") for k, v in S.items()]
