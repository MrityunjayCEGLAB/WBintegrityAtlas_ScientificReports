"""Step 52a: ENCODE antibody characterisations (human) as an independent test of band-size reasoning.

ENCODE standard (TF May 2016, RBP Nov 2016 and ENCODE3 Feb 2014 / Aug 2015 guidelines): primary characterisation by immunoblot or
immunoprecipitation followed by immunoblot ("IP-western"); "the major band is within 20% of the size predicted by the size of the coding region
and corresponds to >50% of all bands on the gel (excluding the antibody bands in the case of an immunoprecipitation)".
Landt et al. 2012 Genome Res 22:1813 (doi:10.1101/gr.136184.111).

Input : inputs/encode/raw/antibody_characterizations_human_embedded.json (ENCODE portal; see inputs/encode/SOURCES.md).
Output: results/52_antibody_validation_datasets/encode_*.tsv and summary_encode.json (merged into summary.json by 52c).
Questions: coverage; pass/fail; failure reasons (band size / extra bands / ...); observed band sizes vs theoretical and gel (apparent) mass;
crowding (ECN, audit priority) vs compliance; per-protein counts of ENCODE gel-validated antibodies.
Band sizes are parsed from free-text captions and reviewer notes by rules (see parse_bands); they are approximate and reported as such."""
import sys, json, re, gzip, collections; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from scipy import stats
from common import load_atlas, REV, RES
RAW = REV / "inputs/encode/raw"; OUT = RES / "52_antibody_validation_datasets"; OUT.mkdir(parents=True, exist_ok=True)
G = json.load(open(RAW / "antibody_characterizations_human_embedded.json"))["@graph"]

# ENCODE target -> UniProt accession (atlas, 20,652 proteins): gene symbol, NCBI Gene ID, then synonym
atl = load_atlas("human")[["accession", "gene_primary", "mw_kda", "audit_priority", "mw_effective_candidate_number", "mw_window_count"]]
app = pd.read_csv(RES / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t")[
    ["accession", "apparent_kda", "apparent_source", "observed_pumba_kda", "predicted_apparent_kda", "ecn_apparent", "class_apparent_atlas"]]
atl = atl.merge(app, on="accession", how="left")
sym2acc = {}
for a, g in zip(atl.accession, atl.gene_primary.fillna("")):
    if g: sym2acc.setdefault(g.upper(), a)
gi = pd.read_csv(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol", "Synonyms"], dtype=str)
geneid2sym = dict(zip(gi.GeneID, gi.Symbol.str.upper()))
syn2sym = {}
for s, syn in zip(gi.Symbol.str.upper(), gi.Synonyms.fillna("-")):
    for x in syn.split("|"):
        if x != "-": syn2sym.setdefault(x.upper(), s)

HISTONE = re.compile(r"^H[1234][A-Z0-9.]*(K\d+|R\d+|S\d+|T\d+)")
def map_target(t):
    lab = t.get("label", ""); kind = "protein"
    if re.match(r"^(eGFP|3xFLAG|FLAG|HA|V5|Myc)-", lab, re.I): return lab, None, "epitope_tag"
    if HISTONE.match(lab) or "histone" in " ".join(t.get("investigated_as", [])) and lab.startswith("H"): return lab, None, "histone_mark"
    base = re.sub(r"phospho.*$", "", lab)
    if base != lab: kind = "modification_specific"
    cands = [base.upper()] + [geneid2sym.get(g.strip("/").split("/")[-1], "") for g in t.get("genes", [])]
    for c in cands:
        if c in sym2acc: return lab, sym2acc[c], kind
    for c in cands:
        s = syn2sym.get(c)
        if s and s in sym2acc: return lab, sym2acc[s], kind
    return lab, None, "unmapped"

# one row per characterisation
GEL = {"immunoblot", "immunoprecipitation", "knockdown or knockout"}   # methods whose read-out is a western blot
rows = []
for r in G:
    ab = r["characterizes"]; t = r["target"]; lab, acc, kind = map_target(t)
    rrid = ";".join(x.split(":", 1)[1] for x in ab.get("dbxrefs", []) if x.startswith("AR:"))
    rev = r.get("characterization_reviews", [])
    rows.append(dict(
        characterization=r["@id"].strip("/").split("/")[-1], method=r["characterization_method"],
        primary_method=r.get("primary_characterization_method", ""), secondary_method=r.get("secondary_characterization_method", ""),
        status=r["status"], target_label=lab, target_kind=kind, accession=acc, investigated_as=";".join(t.get("investigated_as", [])),
        antibody=ab.get("accession"), product_id=ab.get("product_id"), lot_id=ab.get("lot_id"), source=str(ab.get("source", "")).strip("/").split("/")[-1],
        rrid=rrid, clonality=ab.get("clonality", ""), lab=r["lab"]["name"] if isinstance(r.get("lab"), dict) else r.get("lab"),
        biosamples=";".join(sorted({v["biosample_ontology"]["term_name"] for v in rev if isinstance(v.get("biosample_ontology"), dict)})),
        lane_statuses=";".join(f'{v["biosample_ontology"]["term_name"] if isinstance(v.get("biosample_ontology"), dict) else "?"}:{v["lane_status"]}' for v in rev),
        caption=(r.get("caption") or "").replace("\t", " ").replace("\n", " ").strip(),
        reviewer_notes=(r.get("notes") or "").replace("\t", " ").replace("\n", " ").strip(),
        submitter_comment=(r.get("submitter_comment") or "").replace("\t", " ").replace("\n", " ").strip(),
        url="https://www.encodeproject.org" + r["@id"]))
C = pd.DataFrame(rows)
STATUS4 = {"compliant": "compliant", "not compliant": "not compliant", "exempt from standards": "exempt",
           "not reviewed": "pending", "not submitted for review by lab": "pending"}
C["status4"] = C.status.map(STATUS4)

# failure reasons of not-compliant characterisations, matched in reviewer notes, submitter comment and caption
REASONS = collections.OrderedDict([
    ("band_size", r"20 ?%|wrong (?:size|mw|molecular)|deviat|migrat|shift|runs? (?:a bit )?(?:high|low)|too (?:big|small|high|low)|"
                  r"(?:higher|lower|larger|smaller|bigger) than (?:the )?(?:expected|predicted)|"
                  r"not (?:that )?(?:of|at|within|in|near) (?:the )?(?:expected|predicted|correct|right) (?:size|range|mw|molecular)|not in that size range|"
                  r"no band (?:is )?(?:visible |detected |seen )?(?:in|at|of|near|around|within) (?:the )?(?:expected|predicted)|"
                  r"(?:expected|predicted|correct) size.{0,30}(?:not|absent|missing) (?:visible|detected|seen|present)"),
    ("extra_bands", r"50 ?%|multiple bands|several bands|many bands|additional bands?|extra bands?|non[- ]?specific|other bands|more than one band|two bands|"
                    r"strongest (?:band|signal)|major band|predominant|not the (?:major|strongest|dominant)|smear"),
    ("no_or_weak_signal", r"no (?:visible |clear |detectable |distinct )?(?:band|signal|enrichment)|not detect|weak|faint|no specific"),
    ("control_missing_or_igg", r"igg|heavy chain|light chain|control|mock|input"),
])
def reasons(s):
    s = s.lower(); return [k for k, p in REASONS.items() if re.search(p, s)]
txt_notes = (C.reviewer_notes + " || " + C.submitter_comment).str.strip(" |")
C["reasons_notes"] = [";".join(reasons(s)) for s in txt_notes]          # reviewer / submitter text only (stricter)
C["reasons_any"] = [";".join(reasons(a + " " + b)) for a, b in zip(txt_notes, C.caption)]

# band sizes from the free text
NUM = r"~?\s*\d{1,3}(?:\.\d+)?"
KDA = re.compile(rf"((?:{NUM})(?:\s*(?:kDa|kD)?\s*(?:,|,?\s*and|,?\s*or|/|&)\s*{NUM})*)\s*(?:(?:-|–|to)\s*(~?\s*\d{{1,3}}(?:\.\d+)?))?\s*(?:kDa|kD|KDa|KD|kd|Kd|kDA|KDA)\b")
MWCOLON = re.compile(r"molecular weight:\s*(\d{1,3}(?:\.\d+)?)", re.I)
EXP = re.compile(r"expect|predict|approximate size of|approx\.? size|calculated|theoretical|molecular weight|according to|isoform|genecards|uniprot|"
                 r"estimated|should be|size of \w+ is|is ~|known|reported", re.I)
OBS = re.compile(r"detect|observ|visuali[sz]|bands? (?:at|of|around|near|running|migrat|is|was|were|are|~)|major band|strongest|migrat|runn|runs |seen|"
                 r"appear|identified|signal at|doublet|smear|is above|is below|around \d", re.I)
SKIP = re.compile(r"interact|igg|heavy chain|light chain|marker|ladder|gapdh|actin|tubulin|lamin|excised|gel slice|hit \d|mass spec|recombinant", re.I)
NEGATED = re.compile(r"\bno\b|\bnot\b|none|absent|\bfail", re.I)
def parse_bands(text):
    """Return list of (kDa, kind) with kind in expected / observed / observed_at_expected."""
    out = []
    for sent in re.split(r"(?<=[.;!?])\s+(?=[A-Z(*])|\|\|", text):
        if SKIP.search(sent):
            continue
        for m in MWCOLON.finditer(sent):
            out.append((float(m.group(1)), "expected"))
        for m in KDA.finditer(sent):
            nums = [float(x) for x in re.findall(r"\d{1,3}(?:\.\d+)?", m.group(1))]
            if m.group(2):  # range a-b: midpoint of the last number and the upper bound
                nums[-1] = (nums[-1] + float(re.sub(r"[~\s]", "", m.group(2)))) / 2
            pre = sent[max(0, m.start() - 45):m.start()]
            e, o = bool(EXP.search(sent)), bool(OBS.search(sent))
            if o and NEGATED.search(sent):
                kind = "negated" if not e else "expected"
            elif o and e:
                kind = "expected" if re.search(r"expect|predict|size of|weight|is\s*~?$|isoform|according", pre, re.I) and not re.search(r"detect|observ|visuali|band", pre, re.I) \
                    else "observed_at_expected"
            elif o:
                kind = "observed"
            elif e:
                kind = "expected"
            else:
                kind = "unclassified"
            out += [(v, kind) for v in nums if 3 <= v <= 700]
    return out

B = []
for i, r in C.iterrows():
    if r.method not in GEL:
        continue
    for v, k in parse_bands(r.caption + " || " + r.reviewer_notes + " || " + r.submitter_comment):
        B.append(dict(characterization=r.characterization, method=r.method, status4=r.status4, accession=r.accession, target_label=r.target_label,
                      target_kind=r.target_kind, antibody=r.antibody, band_kda=v, kind=k))
B = pd.DataFrame(B).drop_duplicates(["characterization", "band_kda", "kind"])
B = B.merge(atl[["accession", "gene_primary", "mw_kda", "apparent_kda", "apparent_source", "observed_pumba_kda", "predicted_apparent_kda"]], on="accession", how="left")
for col, nm in [("mw_kda", "theo"), ("apparent_kda", "gel"), ("predicted_apparent_kda", "predgel"), ("observed_pumba_kda", "pumba")]:
    B[f"ratio_{nm}"] = B.band_kda / B[col]
# ECN-like count: proteome proteins within +-10% of each reported band (the candidates an editor would face for that band)
mw_sorted = np.sort(atl.mw_kda.to_numpy())
B["n_proteins_within10_of_band"] = np.searchsorted(mw_sorted, 1.1 * B.band_kda, "right") - np.searchsorted(mw_sorted, 0.9 * B.band_kda, "left")
B.to_csv(OUT / "encode_band_sizes_parsed.tsv", sep="\t", index=False)

def within(x, tol): x = x.dropna(); return dict(n=int(len(x)), pct=round(100 * float((np.abs(x - 1) <= tol).mean()), 1)) if len(x) else dict(n=0)
def band_stats(b):
    b = b[b.accession.notna() & (b.target_kind.isin(["protein", "modification_specific"]))]
    res = dict(n_bands=int(len(b)), n_characterisations=int(b.characterization.nunique()), n_targets=int(b.accession.nunique()))
    for nm in ("theo", "gel", "predgel", "pumba"):
        x = b[f"ratio_{nm}"]
        res[nm] = dict(within10=within(x, 0.10), within20=within(x, 0.20),
                       median_abs_log2=round(float(np.nanmedian(np.abs(np.log2(x)))), 3) if x.notna().any() else None,
                       median_ratio=round(float(np.nanmedian(x)), 3) if x.notna().any() else None)
    # paired: is the gel (apparent) mass closer than the theoretical mass?
    p = b.dropna(subset=["ratio_theo", "ratio_gel"])
    if len(p) > 5:
        dt, dg = np.abs(np.log(p.ratio_theo)), np.abs(np.log(p.ratio_gel))
        res["paired_gel_closer_pct"] = round(100 * float((dg < dt).mean()), 1)
        res["paired_wilcoxon_p"] = float(stats.wilcoxon(dt, dg).pvalue) if (dt != dg).any() else None
    pp = b.dropna(subset=["ratio_theo", "ratio_pumba"])
    if len(pp) > 5:
        dt, dg = np.abs(np.log(pp.ratio_theo)), np.abs(np.log(pp.ratio_pumba))
        res["paired_pumba_subset"] = dict(n=int(len(pp)), pumba_closer_pct=round(100 * float((dg < dt).mean()), 1),
                                          wilcoxon_p=float(stats.wilcoxon(dt, dg).pvalue) if (dt != dg).any() else None)
    return res

S = dict(source="ENCODE portal, AntibodyCharacterization objects, Homo sapiens target (search API, frame=embedded), fetched 2026-12-01",
         guideline_quote=("Current acceptable parameters are that the major band is within 20% of the size predicted by the size of the coding region and "
                          "corresponds to >50% of all bands on the gel (excluding the antibody bands in the case of an immunoprecipitation)."),
         guideline_documents=["https://www.encodeproject.org/documents/c7cb0632-7e5f-455e-9119-46a54f160711/@@download/attachment/ENCODE_Approved_May_2016_TF_Antibody%20Characterization_Guidelines.pdf",
                              "https://www.encodeproject.org/documents/fb70e2e7-8a2d-425b-b2a0-9c39fa296816/@@download/attachment/ENCODE_Approved_Nov_2016_RBP_Antibody_Characterization_Guidelines.pdf",
                              "https://www.encodeproject.org/documents/88dc12f7-c72d-4b43-a6cd-c6f3a9d08821/@@download/attachment/Antibody_Characterization_ENCODE3_February2014.pdf"],
         n_characterisations_all_methods=int(len(C)), by_method=C.method.value_counts().to_dict(),
         status_by_method={m: g.status4.value_counts().to_dict() for m, g in C.groupby("method")},
         target_kind=C.drop_duplicates("target_label").target_kind.value_counts().to_dict())
for nm, sub in [("immunoblot", C[C.method == "immunoblot"]), ("immunoblot_or_ipwestern", C[C.method.isin(["immunoblot", "immunoprecipitation"])]),
                ("gel_based_all", C[C.method.isin(GEL)])]:
    rev = sub[sub.status4.isin(["compliant", "not compliant"])]
    S[nm] = dict(characterisations=int(len(sub)), antibodies_lots=int(sub.antibody.nunique()), products=int(sub.product_id.nunique()),
                 target_labels=int(sub.target_label.nunique()), mapped_proteins=int(sub.accession.nunique()),
                 status=sub.status4.value_counts().to_dict(),
                 pct_not_compliant_of_reviewed=round(100 * float((rev.status4 == "not compliant").mean()), 1),
                 compliant_antibodies=int(sub[sub.status4 == "compliant"].antibody.nunique()),
                 compliant_proteins=int(sub[(sub.status4 == "compliant") & sub.accession.notna()].accession.nunique()),
                 not_compliant_proteins=int(sub[(sub.status4 == "not compliant") & sub.accession.notna()].accession.nunique()))
    nc = sub[sub.status4 == "not compliant"]
    rn = collections.Counter(x for s in nc.reasons_notes for x in s.split(";") if x)
    ra = collections.Counter(x for s in nc.reasons_any for x in s.split(";") if x)
    S[nm]["failure_reasons"] = dict(n_not_compliant=int(len(nc)), n_with_reviewer_or_submitter_text=int((txt_notes[nc.index] != "").sum()),
                                    from_notes_only=dict(rn), from_notes_or_caption=dict(ra),
                                    size_or_extra_bands_notes=int(nc.reasons_notes.str.contains("band_size|extra_bands").sum()),
                                    size_or_extra_bands_any=int(nc.reasons_any.str.contains("band_size|extra_bands").sum()))
# verbatim examples of size / extra-band failures (reviewer notes)
ex = C[(C.status4 == "not compliant") & C.method.isin(["immunoblot", "immunoprecipitation"]) & C.reasons_notes.str.contains("band_size")]
S["examples_size_failures"] = [dict(target=r.target_label, antibody=f"{r.source} {r.product_id} lot {r.lot_id} ({r.antibody})", method=r.method,
                                    reviewer_notes=r.reviewer_notes, submitter_comment=r.submitter_comment, url=r.url) for r in ex.head(400).itertuples()
                               if len(r.reviewer_notes) > 25][:8]

# band-size analysis
S["bands"] = dict(kinds=B.kind.value_counts().to_dict())
Bp = B[B.method.isin(["immunoblot", "immunoprecipitation"])]
S["bands"]["stated_expected_vs_uniprot"] = band_stats(Bp[Bp.kind == "expected"])
S["bands"]["observed_strict_all"] = band_stats(Bp[Bp.kind == "observed"])
S["bands"]["observed_strict_compliant"] = band_stats(Bp[(Bp.kind == "observed") & (Bp.status4 == "compliant")])
S["bands"]["observed_strict_not_compliant"] = band_stats(Bp[(Bp.kind == "observed") & (Bp.status4 == "not compliant")])
S["bands"]["observed_incl_at_expected_all"] = band_stats(Bp[Bp.kind.isin(["observed", "observed_at_expected"])])
_o = Bp[Bp.kind == "observed"]; _single = _o.groupby("characterization").band_kda.transform("size") == 1
S["bands"]["observed_strict_single_band_characterisations"] = band_stats(_o[_single])
ob = Bp[(Bp.kind == "observed") & Bp.ratio_theo.notna()]
off = ob[np.abs(ob.ratio_theo - 1) > 0.2]
S["bands"]["off_size_observed_bands"] = dict(n=int(len(off)), share_of_observed=round(100 * len(off) / max(len(ob), 1), 1),
                                             above_pct=round(100 * float((off.ratio_theo > 1).mean()), 1) if len(off) else None,
                                             median_proteins_within10_of_band=float(off.n_proteins_within10_of_band.median()) if len(off) else None)

# crowding versus compliance (antibody-target level, immunoblot or IP-western)
sub = C[C.method.isin(["immunoblot", "immunoprecipitation"]) & C.status4.isin(["compliant", "not compliant"]) & C.accession.notna()]
ab = sub.groupby(["antibody", "accession"]).status4.apply(lambda s: "compliant" if (s == "compliant").any() else "not compliant").reset_index()
ab = ab.merge(atl, on="accession", how="left"); ab["fail"] = (ab.status4 == "not compliant").astype(int)
cr = dict(n_antibody_target_pairs=int(len(ab)), n_fail=int(ab.fail.sum()), pct_fail=round(100 * ab.fail.mean(), 1))
for col in ("mw_effective_candidate_number", "ecn_apparent", "mw_kda"):
    a, b = ab.loc[ab.fail == 1, col].dropna(), ab.loc[ab.fail == 0, col].dropna()
    cr[col] = dict(median_fail=round(float(a.median()), 2), median_pass=round(float(b.median()), 2),
                   mannwhitney_p=float(stats.mannwhitneyu(a, b).pvalue), auc=round(float(stats.mannwhitneyu(a, b).statistic / (len(a) * len(b))), 3))
cr["fail_pct_by_priority"] = {k: dict(n=int(len(g)), pct_fail=round(100 * g.fail.mean(), 1)) for k, g in ab.groupby("audit_priority")}
cr["fail_pct_by_apparent_priority"] = {k: dict(n=int(len(g)), pct_fail=round(100 * g.fail.mean(), 1)) for k, g in ab.groupby("class_apparent_atlas")}
t = pd.crosstab(ab.audit_priority == "high", ab.fail); cr["fisher_high_vs_rest_p"] = float(stats.fisher_exact(t.values)[1]) if t.shape == (2, 2) else None
ab["ecn_q"] = pd.qcut(ab.mw_effective_candidate_number, 4, labels=["Q1 least crowded", "Q2", "Q3", "Q4 most crowded"])
cr["fail_pct_by_ecn_quartile"] = {str(k): dict(n=int(len(g)), pct_fail=round(100 * g.fail.mean(), 1)) for k, g in ab.groupby("ecn_q", observed=True)}
# logistic: fail ~ log ECN + log mass (mass adjusts for the mass-dependence of ECN)
try:
    from sklearn.linear_model import LogisticRegression
    X = np.column_stack([np.log(ab.mw_effective_candidate_number), np.log(ab.mw_kda)]); Xs = (X - X.mean(0)) / X.std(0)
    lr = LogisticRegression(C=1e6).fit(Xs, ab.fail); cr["logit_std_coef_logECN_logMass"] = [round(float(x), 3) for x in lr.coef_[0]]
    import statsmodels.api as sm
    m = sm.Logit(ab.fail.to_numpy(), sm.add_constant(Xs)).fit(disp=0)
    cr["logit_pvalues_logECN_logMass"] = [float(x) for x in m.pvalues[1:]]
    m1 = sm.Logit(ab.fail.to_numpy(), sm.add_constant(Xs[:, :1])).fit(disp=0); cr["logit_logECN_only_coef_p"] = [round(float(m1.params[1]), 3), float(m1.pvalues[1])]
except Exception as e:
    cr["logit_error"] = str(e)
# size-specific failures vs crowding
sz = sub[sub.status4 == "not compliant"].assign(size_fail=lambda d: d.reasons_notes.str.contains("band_size")).merge(atl, on="accession")
cr["size_failures_vs_other_failures_ECN_median"] = dict(size=float(sz[sz.size_fail].mw_effective_candidate_number.median()) if sz.size_fail.any() else None,
                                                        other=float(sz[~sz.size_fail].mw_effective_candidate_number.median()))
S["crowding_vs_compliance"] = cr
ab.to_csv(OUT / "encode_antibody_target_compliance.tsv", sep="\t", index=False)

# per-protein counts of compliant antibodies
def per_protein(mask, name):
    d = C[mask & C.accession.notna() & (C.status4 == "compliant")]
    return d.groupby("accession").agg(**{f"{name}_antibodies": ("antibody", "nunique"), f"{name}_products": ("product_id", "nunique")})
P = atl[["accession", "gene_primary", "mw_kda"]].set_index("accession")
P = P.join(per_protein(C.method == "immunoblot", "encode_immunoblot_compliant"))
P = P.join(per_protein(C.method == "immunoprecipitation", "encode_ipwestern_compliant"))
P = P.join(per_protein(C.method.isin(["immunoblot", "immunoprecipitation"]), "encode_wb_or_ipwb_compliant"))
P = P.join(per_protein(C.method == "knockdown or knockout", "encode_knockdown_wb_compliant"))
nc_ = C[C.accession.notna() & (C.status4 == "not compliant") & C.method.isin(["immunoblot", "immunoprecipitation"])].groupby("accession").antibody.nunique()
P["encode_wb_or_ipwb_not_compliant_antibodies"] = nc_
anyc = C[C.accession.notna()].groupby("accession").antibody.nunique(); P["encode_any_characterised_antibodies"] = anyc
P = P.fillna(0)
for c in P.columns[2:]: P[c] = P[c].astype(int)
# compliant product ids (for de-duplication against other sources in 52c)
prod = C[C.accession.notna() & (C.status4 == "compliant") & C.method.isin(["immunoblot", "immunoprecipitation"])]
P["encode_compliant_products_list"] = prod.groupby("accession").apply(lambda g: ";".join(sorted({f"{s}|{p}|{rr}" for s, p, rr in zip(g.source, g.product_id, g.rrid)})))
P["encode_compliant_products_list"] = P["encode_compliant_products_list"].fillna("")
P.reset_index().to_csv(OUT / "encode_per_protein_counts.tsv", sep="\t", index=False)
S["per_protein"] = {c: int((P[c] > 0).sum()) for c in P.columns if c.endswith("_antibodies")}
C.to_csv(OUT / "encode_characterisations_human.tsv", sep="\t", index=False)
(OUT / "summary_encode.json").write_text(json.dumps(S, indent=1, default=str)); print(json.dumps(S, indent=1, default=str))
