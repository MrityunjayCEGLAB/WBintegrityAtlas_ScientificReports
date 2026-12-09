"""Step 63: the biological composition of each molecular-weight neighbourhood: which protein families make it crowded.

Proteins of one family share a domain architecture and therefore a similar length and mass, so large families concentrate in particular mass ranges
(for example the class A G-protein-coupled receptors, most of them olfactory receptors, near 35 kDa). For every neighbourhood of the theoretical-mass
and gel-mass atlases this step counts the proteins of each UniProt protein family (first level of the 'Protein families' field; UniProt download of
29 Nov 2026), lists the largest families, and states the leading term of the audit-burden score (step 61). The result explains the priority class of
a neighbourhood in biological terms; the Explorer shows it for every protein and band (its data files receive the field bins[].fam).

Outputs: results/63_neighbourhood_families/ (bin_families.tsv, high_priority_bins_explained.tsv, largest_families_mass.tsv, summary.json)
and the updated docs/explorer/data/human.json and human_apparent.json."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RES as R, REV, GH

OUT = R / "63_neighbourhood_families"; OUT.mkdir(parents=True, exist_ok=True)
fam = pd.read_csv(REV / "inputs/uniprot_families/human_UP000005640_families.tsv.gz", sep="\t", usecols=["Entry", "Protein families"]).rename(columns={"Entry": "accession", "Protein families": "pf"})
lay = pd.read_csv(R / "61_evidence_layers/protein_layers.tsv.gz", sep="\t")
df = lay.merge(fam, on="accession", how="left")
def top_family(s):
    if not isinstance(s, str) or not s.strip(): return "no family annotated"
    f = s.split(";")[0].split(",")[0].strip()
    return f[0].upper() + f[1:] if f else "no family annotated"
df["family"] = df.pf.map(top_family)
lead = pd.read_csv(R / "61_evidence_layers/bin_leading_terms.tsv", sep="\t")

rows = []
for atlas, mcol, ccol in (("theoretical", "mw_kda", "class_theoretical_atlas"), ("gel", "apparent_kda", "class_apparent_atlas")):
    b = lead[lead.atlas == atlas].reset_index(drop=True)
    idx = np.clip(np.searchsorted(b.start.values, df[mcol].values, side="right") - 1, 0, len(b) - 1)
    df["bin_" + atlas] = idx
    for i, g in df.groupby("bin_" + atlas):
        vc = g.family[g.family != "no family annotated"].value_counts()
        top = [(f, int(n)) for f, n in vc.head(3).items()]
        bb = b.iloc[i]
        rows.append(dict(atlas=atlas, start=bb.start, end=bb.end, N=int(bb.N), cls=bb.cls, score=bb.score, leading_term=bb.leading_term,
                         n_families=int(vc.size), n_unannotated=int((g.family == "no family annotated").sum()),
                         top_family=top[0][0] if top else "", top_family_n=top[0][1] if top else 0,
                         top_family_share_pct=round(100 * top[0][1] / len(g), 1) if top else 0.0,
                         top3=" | ".join(f"{f} ({n})" for f, n in top)))
BF = pd.DataFrame(rows).sort_values(["atlas", "start"]); BF.to_csv(OUT / "bin_families.tsv", sep="\t", index=False)
HP = BF[BF.cls == "high"].sort_values(["atlas", "score"], ascending=[True, False]); HP.to_csv(OUT / "high_priority_bins_explained.tsv", sep="\t", index=False)

# whole-proteome view: which families concentrate in the crowded 30-50 kDa region
mid = df[(df.mw_kda >= 30) & (df.mw_kda < 50)]
conc = (mid.family.value_counts() / df.family.value_counts()).dropna()
big = df.family.value_counts(); big = big[(big >= 40) & (big.index != "no family annotated")]
fam_mass = df[df.family.isin(big.index)].groupby("family").mw_kda.agg(["count", "median", lambda x: np.percentile(x, 25), lambda x: np.percentile(x, 75)])
fam_mass.columns = ["n", "median_kda", "q25_kda", "q75_kda"]; fam_mass = fam_mass.sort_values("n", ascending=False); fam_mass.to_csv(OUT / "largest_families_mass.tsv", sep="\t")
t34 = BF[(BF.atlas == "theoretical") & (BF.start == 34.0)].iloc[0]
gpcr = df[(df.mw_kda >= 34) & (df.mw_kda < 36) & df.family.str.startswith("G protein-coupled receptor 1 ")]
S = dict(n_proteins=len(df), pct_with_family=round(100 * (df.family != "no family annotated").mean(), 1),
         bin_34_36=dict(N=int(t34.N), top3=t34.top3, gpcr1=int(len(gpcr)), gpcr1_olfactory=int(gpcr.gene_primary.fillna("").str.match(r"^OR\d").sum())),
         high_bins_theoretical=HP[HP.atlas == "theoretical"][["start", "end", "N", "leading_term", "top3"]].to_dict(orient="records"),
         largest_families=fam_mass.head(12).round(1).reset_index().to_dict(orient="records"))
json.dump(S, open(OUT / "summary.json", "w"), indent=1, default=float)

# Explorer data: largest families per neighbourhood (human datasets)
EX = GH / "docs/explorer/data"
for fn, atlas in (("human.json", "theoretical"), ("human_apparent.json", "gel")):
    d = json.load(open(EX / fn)); sub = BF[BF.atlas == atlas].set_index("start")
    n = 0
    for b in d["bins"]:
        if b["lo"] in sub.index:
            r = sub.loc[b["lo"]]; b["fam"] = [[f.rsplit(" (", 1)[0], int(f.rsplit(" (", 1)[1][:-1])] for f in r.top3.split(" | ") if f]; n += 1
    json.dump(d, open(EX / fn, "w"), separators=(",", ":"))
    print(fn, "bins given families:", n, "of", len(d["bins"]))
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 140)
print(HP[HP.atlas == "theoretical"][["start", "end", "N", "leading_term", "top3"]].to_string(index=False))
print(fam_mass.head(12).round(1).to_string()); print(S["bin_34_36"])
