"""Step 21: family patterns matched as whole words.

The released human_family_patterns.tsv matches name terms as unanchored substrings (case-insensitive) in "GENE protein name", so e.g.
'actin' matches 'interacting', 'contactin', 'dynactin', 'prolactin'; 'lamin' matches 'laminin'; 'histone' matches 'histone deacetylase';
'mitochondrial' matches ~1,000 mitochondrial proteins that are not fraction markers; 'p21' matches 'p21-activated kinase'.
Here (i) the tags are counted under the released and the corrected patterns, (ii) the bin table, scores and classes are recomputed with the
corrected families (markers and signalling unchanged), and (iii) the corrected patterns are written to a separate config file (the released file is unchanged).
Outputs: results/21_family_patterns/ and configs/human_family_patterns_wordboundary.tsv"""
import sys, re; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
out = RES / "21_family_patterns"; out.mkdir(parents=True, exist_ok=True)
REL = pd.read_csv(GH / "configs/human_family_patterns.tsv", sep="\t")
# corrected patterns: gene symbols anchored at the start, protein-name terms bounded by \b
FIX = {
 "MAPK cascade": r"^(MAPK\d+|MAP2K\d+|MAP3K\d+)\b|\bmitogen-activated protein kinase\b",
 "AKT pathway": r"^AKT\d\b|\bRAC-(alpha|beta|gamma) serine/threonine-protein kinase\b",
 "JAK-STAT": r"^(JAK\d|STAT\d\w*)\b|\bsignal transducer and activator of transcription\b",
 "NF-kB/Rel": r"^(NFKB1|NFKB2|RELA|RELB|REL)\b|\bnuclear factor NF-kappa-B\b|\btranscription factor (RelB|p65)\b",
 "Apoptosis caspase/BCL": r"^(CASP\d+|BCL2\w*)\b|\bcaspase-\d+\b|\bapoptosis regulator\b",
 "Cell-cycle CDK/cyclin": r"^(CDK\d+\w*|CCN[A-Z]\d*)\b|\bcyclin-dependent kinase\b|\b(G\d/mitotic-specific )?cyclin-[A-Z]\d?\b",
 "FOXO/SMAD transcription": r"^(FOXO\d|SMAD\d)\b|\bforkhead box protein O\d\b|\bmothers against decapentaplegic\b",
 "Heat shock proteins": r"^(HSPA\d+\w*|HSPB\d+|HSP90\w+|HSPD1|HSPE1|HSPH1)\b|\bheat shock\b",
 "Tubulin family": r"^(TUBA\w+|TUBB\w*)\b|\btubulin (alpha|beta)\b",
 "Actin family": r"^(ACTB|ACTG1|ACTG2|ACTA1|ACTA2|ACTC1|ACTBL2)\b|\bactin, (cytoplasmic|alpha|gamma|beta)\b",
 "Histone family": r"^(H1-\d|H2A\w*|H2B\w*|H3\w*|H4\w*)\b|\bhistone H(1|2A|2B|3|4)\b",
 "Lamin family": r"^(LMNA|LMNB1|LMNB2)\b|\b(pre)?lamin-[AB]\d?\b",
 "Mitochondrial markers": r"^(VDAC\d|COX4I\d|TOMM\d+|SDH[A-D]|ATP5F1[A-E])\b|\bcytochrome c\b(?! oxidase)",
 "ER markers": r"^(CANX|CALR|P4HB)\b|\bcalnexin\b|\bcalreticulin\b|\bprotein disulfide-isomerase\b",
 "Nuclear receptor PPAR": r"^PPAR[ADG]\b|\bperoxisome proliferator-activated receptor\b",
 "p53 pathway": r"^(TP53|MDM2|MDM4|CDKN1A)\b|\bcellular tumor antigen p53\b|\bcyclin-dependent kinase inhibitor 1\b",
}
assert set(FIX) == set(REL.family)
df = load_atlas("human"); text = (df.gene_primary.fillna("").astype(str) + " " + df.protein_name.fillna("").astype(str))
rows, newfam = [], [[] for _ in range(len(df))]
for _, r in REL.iterrows():
    old = text.str.contains(re.compile(r.regex, re.I)); new = text.str.contains(re.compile(FIX[r.family], re.I))
    for i in np.where(new)[0]: newfam[i].append(r.family)
    lost = text[old & ~new]
    rows.append(dict(family=r.family, released_regex=r.regex, corrected_regex=FIX[r.family], tagged_released=int(old.sum()), tagged_corrected=int(new.sum()), removed=int((old & ~new).sum()), added=int((new & ~old).sum()),
                     examples_removed="; ".join(lost.str.slice(0, 50).head(5))))
T = pd.DataFrame(rows); T.to_csv(out / "family_tag_counts.tsv", sep="\t", index=False)
d2 = df.copy(); d2["families"] = ["; ".join(sorted(set(x))) for x in newfam]
t0, _ = bin_table(df); s0 = score(t0); c0 = classify(s0); t1, _ = bin_table(d2); s1 = score(t1); c1 = classify(s1)
b = np.floor(df.mw_kda / 2).astype(int); m0 = dict(zip(t0.bin, c0)); m1 = dict(zip(t1.bin, c1)); hi0, hi1 = set(t0.start[c0 == "high"]), set(t1.start[c1 == "high"])
S = dict(proteins_with_any_family_released=int((df.families.fillna("") != "").sum()), proteins_with_any_family_corrected=int((d2.families != "").sum()),
         spearman_bin_scores=float(spearmanr(s0, s1)[0]), bins_changing_class=int((c0 != c1).sum()), n_bins=len(c0), jaccard_high_bins=len(hi0 & hi1) / len(hi0 | hi1),
         high_bins_released=len(hi0), high_bins_corrected=len(hi1), top_bin_released=f"{t0.start[np.argmax(s0)]:.0f}-{t0.end[np.argmax(s0)]:.0f}", top_bin_corrected=f"{t1.start[np.argmax(s1)]:.0f}-{t1.end[np.argmax(s1)]:.0f}",
         pct_proteins_high_released=100 * float(np.mean([m0[x] == "high" for x in b])), pct_proteins_high_corrected=100 * float(np.mean([m1[x] == "high" for x in b])),
         max_F_released=int(t0.F.max()), max_F_corrected=int(t1.F.max()))
pd.DataFrame([S]).T.rename(columns={0: "value"}).to_csv(out / "effect_on_scores.tsv", sep="\t")
t1.assign(score=s1, cls=c1, cls_released=c0).to_csv(out / "bin_table_corrected_families.tsv", sep="\t", index=False)
REL.assign(regex=REL.family.map(FIX), note=REL.note + " [word-boundary corrected, revision R1]").to_csv(GH / "configs/human_family_patterns_wordboundary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(T.drop(columns=["released_regex", "corrected_regex"]).to_string()); [print(f"{k}: {v}") for k, v in S.items()]
