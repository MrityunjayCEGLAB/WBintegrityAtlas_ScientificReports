"""Step 11: specificity of the annotation layers (conservative marker list, regular-expression family tagging).

(a) audit of family and signalling matches: how many come only from free-text protein names, which short signalling prefixes are non-specific, with examples;
(b) sensitivity: family matching on gene symbols only, stricter signalling prefixes and an extended marker panel, and their effect on bin ranking and classes.
Outputs: results/11_annotation_specificity/"""
import sys, re; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_pipeline import *
from scipy.stats import spearmanr
out = RES / "11_annotation_specificity"; out.mkdir(parents=True, exist_ok=True)
CF = GH / "configs"
EXT_MARKERS = ["HDAC1", "LAMP1", "GOLGA2", "EEA1", "PDIA3", "HSPA5", "RAN", "EEF1A1", "PPIA", "B2M", "YWHAZ", "LDHA", "PGK1", "VIM", "CALM1", "SOD1", "CAT", "RPS6", "RPL13A", "ATP5F1B", "CYCS", "NUP62", "SP1", "H2AZ1", "H4C1", "TUBA4A", "TUBB4B", "TUBG1", "ACTG1", "ACTA2", "KPNB1", "CLTC", "AIF1", "PRKDC", "SEC61B", "RAB5A", "RAB7A", "ALB", "TOP1", "NPM1"]
rows, fam_rows, ex_rows = [], [], []
for sp in ["human", "mouse"]:
    pre = CFG_PREFIX[sp]; c = CFG[sp]
    d = load_atlas(sp); fam_df = pd.read_csv(c / f"{pre}_family_patterns.tsv", sep="\t"); sig_df = pd.read_csv(c / f"{pre}_signaling_prefixes.tsv", sep="\t")
    g = d.gene_primary.fillna("").astype(str); nm = d.protein_name.fillna("").astype(str)
    # (a) family audit: matches on the gene symbol vs matches only in the protein name
    new_fams = [[] for _ in range(len(d))]; gene_only = [[] for _ in range(len(d))]
    for _, r in fam_df.iterrows():
        rx = re.compile(r.regex, re.I); hit_gene = g.map(lambda x: bool(rx.search(x))); hit_any = (g + " " + nm).map(lambda x: bool(rx.search(x)))
        name_only = hit_any & ~hit_gene
        fam_rows.append(dict(species=sp, family=r.family, matched_total=int(hit_any.sum()), matched_by_gene_symbol=int(hit_gene.sum()), matched_only_by_protein_name_text=int(name_only.sum()), share_name_only_pct=100 * name_only.sum() / max(hit_any.sum(), 1),
                             examples_name_only="; ".join((g[name_only] + " | " + nm[name_only].str.slice(0, 45)).head(4))))
        for i in np.where(hit_gene)[0]: gene_only[i].append(r.family)
    d_strict = d.copy(); d_strict["families"] = ["; ".join(sorted(set(x))) for x in gene_only]
    # signalling audit: matches per prefix; NS = short prefixes judged non-specific
    for _, r in sig_df.iterrows():
        mk = g.str.upper().str.startswith(r.prefix.upper()); ex_rows.append(dict(species=sp, prefix=r.prefix, n_matched=int(mk.sum()), examples="; ".join(g[mk].head(8))))
    NS = {"RB", "REL", "RAS", "RHO", "PRK", "SRC"}
    keep = [p.upper() for p in sig_df.prefix if p.upper() not in NS]
    d_sig = d.copy(); d_sig["is_signaling_prefix"] = [any(x.upper().startswith(p) for p in keep) for x in g]
    mk_df = pd.read_csv(c / f"{pre}_marker_genes.tsv", sep="\t"); ext = {x.upper() for x in EXT_MARKERS if sp == "human"} | ({x.upper() for x in EXT_MARKERS} if sp == "mouse" else set())
    d_ext = d.copy(); d_ext["is_marker"] = d.is_marker.astype(str).str.lower().eq("true") | g.str.upper().isin(ext)
    t0, _ = bin_table(d); t0["s"] = score(t0); t0["p"] = classify(t0.s)
    for lab, dd in [("reference", d), ("family matching restricted to gene symbols", d_strict), ("stricter signalling prefixes (RB, REL, RAS, RHO, PRK, SRC removed)", d_sig), ("extended marker panel (+%d genes)" % len(EXT_MARKERS), d_ext)]:
        t, _ = bin_table(dd); t["s"] = score(t); t["p"] = classify(t.s); hi = t[t.p == "high"]; top = t.sort_values("s", ascending=False).iloc[0]
        rows.append(dict(species=sp, variant=lab, n_markers=int(dd.is_marker.astype(str).str.lower().eq("true").sum()), n_signalling=int(dd.is_signaling_prefix.astype(str).str.lower().eq("true").sum()), n_family_tagged=int((dd.families.fillna("") != "").sum()),
                         spearman_bin_score_vs_reference=float(spearmanr(t.s, t0.s)[0]), jaccard_high_vs_reference=jaccard(set(hi.start), set(t0.start[t0.p == "high"])), n_high=len(hi), pct_proteins_in_high=100 * hi.N.sum() / len(dd), top_bin=f"{top.start:g}-{top.end:g}", top_score=float(top.s)))
R = pd.DataFrame(rows); R.to_csv(out / "annotation_variants_sensitivity.tsv", sep="\t", index=False); pd.DataFrame(fam_rows).to_csv(out / "family_pattern_audit.tsv", sep="\t", index=False); pd.DataFrame(ex_rows).to_csv(out / "signalling_prefix_audit.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); print(R.round(3).to_string()); print(pd.DataFrame(fam_rows).query("species=='human'")[["family", "matched_total", "matched_by_gene_symbol", "matched_only_by_protein_name_text", "share_name_only_pct"]].round(1).to_string()); print(pd.DataFrame(ex_rows).query("species=='human'")[["prefix", "n_matched", "examples"]].to_string())
