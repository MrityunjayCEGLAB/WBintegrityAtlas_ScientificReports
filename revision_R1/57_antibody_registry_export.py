"""Step 57: target genes for the full Antibody Registry export (antibodies_export.csv, downloaded on 2 Dec 2026 after logging in at
antibodyregistry.org; 6 columns: rrid, ab_name, catalog_num, cat_alt, vendor_name, proper_citation; CC0).

The export has no target field, so each record is assigned to a human gene from its name:
  1. the name is cleaned of host/target species words, clonality, conjugates and fluorophores, clone names in brackets, phospho-site labels and
     generic words ('antibody', 'purified', ...); secondary antibodies (anti-IgG, anti-IgM, ...) are skipped;
  2. each remaining token (and the hyphen-free form, e.g. 'MMP-9' -> 'MMP9') is looked up among the primary gene symbols of the atlas, then among
     NCBI Gene synonyms that are unique to one gene and are not another gene's symbol; the remaining text is also compared with the NCBI full name;
  3. a record is assigned only if all matching tokens point to the same gene;
  4. the target species is read from the name ('anti-mouse', 'mouse CD45', 'Hu', ...); records whose name names a non-human target are counted
     separately (orthologue antibodies) and are not used for the human counts.
Validation: the 3,067 records retrieved earlier from the Registry API with their curated target (step 51a) are compared with the name-based assignment.
Outputs (results/57_antibody_registry): protein_registry_antibodies.tsv (per protein: human/unspecified-target records, vendors, orthologue-target
records), validation.tsv, summary.json. Used by steps 47 (tiers), 51b (other antibody sources) and 06 (Explorer)."""
import json, re, gzip, pathlib, sys
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from wbr_engine import load_atlas
from common import REV, RES; OUT = RES / "57_antibody_registry"; OUT.mkdir(parents=True, exist_ok=True)
SRC = REV / "inputs/antibody_manual/antibody_registry/antibodies_export.csv"
if not SRC.exists():   # the repository holds the export xz-compressed (41.7 MB); pandas reads it directly
    SRC = pathlib.Path(__file__).resolve().parent / "inputs/antibody_manual/antibody_registry/antibodies_export.csv.xz"

atlas = load_atlas("human"); atlas["G"] = atlas.gene_primary.fillna("").str.upper()
sym2acc = {}
for a, g in zip(atlas.accession, atlas.G):
    if g: sym2acc.setdefault(g, []).append(a)
sym = {g: v[0] for g, v in sym2acc.items() if len(v) == 1}                       # symbols shared by several entries are not used
# NCBI Gene synonyms and full names (protein-coding genes)
syn_cnt, syn_map, full = {}, {}, {}
with gzip.open(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", "rt") as fh:
    next(fh)
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if f[9] != "protein-coding": continue
        s = f[2].upper()
        if s not in sym: continue
        for x in f[4].split("|"):
            x = x.upper()
            if x != "-" and len(x) >= 3: syn_cnt[x] = syn_cnt.get(x, 0) + 1; syn_map[x] = s
        for nm in [f[8], f[11]] + f[13].split("|"):
            nm = re.sub(r"[^a-z0-9]+", " ", nm.lower()).strip()
            if len(nm) >= 6: full.setdefault(nm, set()).add(s)
alias = {x: s for x, s in syn_map.items() if syn_cnt[x] == 1 and x not in sym}
full = {k: next(iter(v)) for k, v in full.items() if len(v) == 1}

SPECIES = r"human|hu|mouse|ms|murine|rat|rabbit|goat|sheep|donkey|chicken|hamster|guinea\s*pig|llama|alpaca|horse|bovine|cow|pig|porcine|dog|canine|cat|feline|monkey|rhesus|zebrafish|xenopus|drosophila|yeast|camel|bat|ferret"
NONHUMAN = r"mouse|ms|murine|rat|rabbit|goat|sheep|donkey|chicken|hamster|guinea\s*pig|llama|horse|bovine|cow|pig|porcine|dog|canine|cat|feline|monkey|rhesus|zebrafish|xenopus|drosophila|yeast|ferret"
SECONDARY = re.compile(r"\b(igg\d?|igm|iga|ige|igy|f\(ab'?\)2|fab|fc|secondary|isotype|streptavidin|ig\s*kappa|ig\s*lambda)\b", re.I)
NONTARGET = re.compile(r"\b(sars|cov-?\d*|covid|hiv|virus|viral|influenza|hbv|hcv|ebv|hpv|hsv|cmv|bacteri\w*|e\.?\s?coli|staphylococc\w*|plasmodium|"
                       r"tag|his[-\s]?tag|flag|gfp|egfp|yfp|rfp|mcherry|tdtomato|luciferase|myc[-\s]tag|ha[-\s]tag|mhc\s+class|h-2\w*|i-a\w*)\b", re.I)   # non-human or non-protein targets
GREEK = {"ALPHA": "A", "BETA": "B", "GAMMA": "G", "DELTA": "D", "EPSILON": "E", "ZETA": "Z", "KAPPA": "K", "ETA": "H", "THETA": "Q", "IOTA": "I"}
DROP = set("""ANTIBODY ANTIBODIES ANTI MONOCLONAL POLYCLONAL RECOMBINANT PURIFIED AFFINITY CONJUGATED CONJUGATE LABELED LABELLED ANTISERUM SERUM SPECIFIC
           ANTIGEN PROTEIN HUMAN MOUSE RAT RABBIT GOAT SHEEP DONKEY CHICKEN HAMSTER LLAMA HORSE BOVINE PIG DOG MONKEY AND OR THE OF FOR WITH TO IN ON BY
           PHOSPHO PHOSPHORYLATED ACETYL METHYL CLEAVED TOTAL ISOFORM FORM CHAIN SUBUNIT FAMILY MEMBER LIKE TYPE PRECURSOR FRAGMENT DOMAIN TERMINAL TERMINUS
           FITC PE APC HRP AP BIOTIN BIOTINYLATED ALEXA FLUOR DYLIGHT CY3 CY5 CY7 BV BUV PERCP CF AZIDE FREE LOW ENDOTOXIN LEAF ULTRA PURE GRADE KIT ELISA PAIR
           FLOW CYTOMETRY WESTERN BLOT IHC WB IF IP CHIP ICC ALPHA BETA GAMMA DELTA KAPPA RECEPTOR NEW HU MS CLONE MAB PAB PAB IGG""".split())
FLUOR = re.compile(r"\b(alexa\s*fluor|dylight|brilliant\s*violet|brilliant\s*ultraviolet|pe[-/ ]?cy\w*|percp[-/ ]?\w*|apc[-/ ]?\w*|bv\d+|buv\d+|bb\d+|cf\d+|ifluor|atto|janelia|"
                   r"vioblue|viogreen|viobright|pacific\s*blue|pacific\s*orange|super\s*bright|spark\s*\w+|qdot|cyanine\d*|cy\d|fitc|hrp|biotin\w*|\d{3}\s*nm|[0-9]{2,3}\s*lu)\b", re.I)
def target_species(nm):
    s = nm.lower()
    m = re.search(rf"\banti[-\s]+({SPECIES})\b", s)
    if m: return "human" if m.group(1) in ("human", "hu") else "other"
    if re.search(r"\b(hu|human)\b", s): return "human"
    m = re.match(rf"^\s*({NONHUMAN})\s+(?!anti)", s)                          # 'Mouse CD45 ...' (target), not 'Mouse anti-...' (host)
    if m: return "other"
    return "unspecified"
def assign(nm):
    if not isinstance(nm, str) or SECONDARY.search(nm): return None, "secondary or empty"
    if NONTARGET.search(nm): return None, "non-human or tag target"
    s = re.sub(r"\[[^\]]*\]", " ", nm)                                            # [Alexa Fluor 350], [SC69-03]
    s = re.sub(r"\((?:p?[STY]\d+|[A-Z][a-z]{2}\d+[^)]*|clone[^)]*|[A-Z0-9]+[-.][A-Z0-9.-]+|[A-Z]{2,}\d+[A-Z0-9]*)\)", " ", s)   # (Ser292), (OTI1H8), (EPR6452)
    s = FLUOR.sub(" ", s)
    s = re.sub(r"\banti[-\s]+", " ", s, flags=re.I)
    toks = [t for t in re.split(r"[\s,;/()+]+", s) if t]
    hits = set()
    for k, t in enumerate(toks):
        T = t.upper().strip(".-:'\"")
        if not T or T in DROP or len(T) < 2: continue
        nx = toks[k + 1].upper() if k + 1 < len(toks) else ""
        if nx in GREEK:                                                          # 'CEBP delta' -> CEBPD; unresolved Greek suffix -> ambiguous
            cg = T.replace("-", "") + GREEK[nx]
            if cg in sym: hits.add(cg); continue
            if T in sym or T in alias: return None, "ambiguous"
        for c in (T, T.replace("-", ""), T.replace("-", "").replace(".", "")):
            if c in sym: hits.add(c); break
            if c in alias: hits.add(alias[c]); break
    if not hits:
        rest = re.sub(r"[^a-z0-9]+", " ", re.sub(rf"\b({SPECIES}|anti|antibody|antibodies|monoclonal|polyclonal|recombinant|purified|affinity|conjugated?)\b", " ", s.lower())).strip()
        if rest in full: hits.add(full[rest])
    if len(hits) == 1: return next(iter(hits)), "assigned"
    return None, ("ambiguous" if hits else "no gene found")

print("reading", SRC.name)
X = pd.read_csv(SRC, dtype=str, usecols=["rrid", "ab_name", "catalog_num", "vendor_name"]).fillna("")
X = X.drop_duplicates("rrid")
res = [assign(n) for n in X.ab_name]
X["gene"] = [r[0] for r in res]; X["status"] = [r[1] for r in res]; X["species"] = [target_species(n) for n in X.ab_name]
X["accession"] = X.gene.map(sym)
status_counts = X.status.value_counts().to_dict()
H = X[X.accession.notna() & (X.species != "other")]; O = X[X.accession.notna() & (X.species == "other")]

# validation against the curated targets of the API records (step 51a)
V = pd.read_csv(REV / "inputs/antibody_manual/antibody_registry/registry_hits_for_antibodypedia_zero.tsv", sep="\t", dtype=str).fillna("").drop_duplicates("rrid")
VV = V.merge(X[["rrid", "accession", "status"]].rename(columns={"accession": "acc_name", "status": "name_status"}), on="rrid", how="left")
VV["in_export"] = VV.name_status.notna(); VV["agree"] = VV.acc_name == VV.accession
ve = VV[VV.in_export]
val = dict(n_api_records=int(len(VV)), n_in_export=int(len(ve)), n_assigned=int(ve.acc_name.notna().sum()),
           pct_assigned_correct=100 * float(ve.agree.sum() / max(1, ve.acc_name.notna().sum())), pct_recovered=100 * float(ve.agree.mean()))
VV.to_csv(OUT / "validation.tsv", sep="\t", index=False)

per = (H.groupby("accession").agg(registry_antibodies=("rrid", "size"), registry_vendors=("vendor_name", lambda v: len(set(v))),
                                   registry_top_vendors=("vendor_name", lambda v: "|".join(pd.Series(list(v)).value_counts().index[:4])),
                                   registry_example_rrids=("rrid", lambda v: "|".join(list(v)[:3]))))
orth = O.groupby("accession").size().rename("registry_orthologue_target")
P = atlas[["accession", "gene_primary", "mw_kda"]].merge(per, on="accession", how="left").merge(orth, on="accession", how="left")
for c in ("registry_antibodies", "registry_vendors", "registry_orthologue_target"): P[c] = P[c].fillna(0).astype(int)
A = pd.read_csv(RES / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t")[["accession", "antibodies"]]
P = P.merge(A, on="accession", how="left"); P["antibodies"] = P.antibodies.fillna(0).astype(int)
P.to_csv(OUT / "protein_registry_antibodies.tsv", sep="\t", index=False)

# analyses
from scipy.stats import spearmanr
rho = spearmanr(P.antibodies, P.registry_antibodies).correlation
zero = P[P.antibodies == 0]
rng = np.random.default_rng(57); mw = P.mw_kda.to_numpy(float); ra = P.registry_antibodies.to_numpy(float); g2i = {g: i for i, g in enumerate(P.gene_primary.fillna("").str.upper())}
pairs = pd.read_csv(RES / "41_antibody_availability/pairs_antibody_counts.tsv", sep="\t")
src_idx = [g2i[s.upper()] for s in pairs.source.drop_duplicates() if s.upper() in g2i]
obs = float(np.median(ra[src_idx])); R = 5000; null = np.empty(R)
pools = [np.where(np.abs(mw - mw[i]) <= 0.1 * mw[i])[0] for i in src_idx]
for r in range(R): null[r] = np.median([ra[rng.choice(p)] for p in pools])
p_src = (1 + float((null >= obs).sum())) / (1 + R)
pe = pd.read_csv(RES / "44_missing_proteins/protein_existence.tsv", sep="\t")[["accession", "pe"]]
Q = P.merge(pe, on="accession", how="left")
S = dict(source=f"{SRC.name} ({SRC.stat().st_size / 1e6:.0f} MB; downloaded by the author, 2 Dec 2026)", n_records=int(len(X)), n_vendors=int(X.vendor_name.nunique()),
         status_counts={k: int(v) for k, v in status_counts.items()}, n_assigned_human_atlas=int(len(H)), n_assigned_orthologue_target=int(len(O)),
         pct_records_assigned=100 * float((X.accession.notna()).mean()),
         n_proteins_with_registry_antibody=int((P.registry_antibodies > 0).sum()), pct_proteins_with_registry_antibody=100 * float((P.registry_antibodies > 0).mean()),
         median_registry_antibodies=float(P.registry_antibodies.median()), spearman_vs_antibodypedia=float(rho), validation=val,
         antibodypedia_zero=dict(n=int(len(zero)), with_registry=int((zero.registry_antibodies > 0).sum()), with_registry_api_step51a=394),
         documented_sources=dict(n=len(src_idx), median_registry=obs, null_median_mean=float(null.mean()), perm_p=p_src),
         missing_proteins=dict(pct_pe1_with_registry=100 * float((Q[Q.pe == 1].registry_antibodies > 0).mean()),
                               pct_pe2_4_with_registry=100 * float((Q[Q.pe.isin([2, 3, 4])].registry_antibodies > 0).mean()),
                               median_pe1=float(Q[Q.pe == 1].registry_antibodies.median()), median_pe2_4=float(Q[Q.pe.isin([2, 3, 4])].registry_antibodies.median())))
# candidate pools restricted to proteins with an antibody listing (HPA/Antibodypedia/CPTC, as in step 05), with and without the Registry
from wbr_engine import bin_table, score, classify, ecn_at
full = load_atlas("human"); uf = pd.read_csv(REV / "inputs/human_uniprot_features.tsv", sep="\t", low_memory=False, usecols=["Entry", "Antibodypedia", "CPTC", "HPA"]).rename(columns={"Entry": "accession"})
full = full.merge(uf, on="accession", how="left").merge(P[["accession", "registry_antibodies"]], on="accession", how="left")
fm = full.mw_kda.to_numpy(float); full_ecn = float(np.median(ecn_at(fm, fm, 1.0)))
def pool(sub, label):
    m = sub.mw_kda.to_numpy(float); t_, _ = bin_table(sub); t_["score"] = score(t_); t_["prio"] = classify(t_.score); e = ecn_at(m, m, 1.0)
    return dict(pool=label, n_candidates=int(len(sub)), pct_of_full_proteome=100 * len(sub) / len(full), ECN_median=float(np.median(e)),
                ECN_median_change_vs_full_pct=100 * (float(np.median(e)) / full_ecn - 1), pct_proteins_in_high=100 * float(t_[t_.prio == "high"].N.sum()) / len(sub))
lst = full.Antibodypedia.notna() | full.HPA.notna() | full.CPTC.notna(); rg = full.registry_antibodies.fillna(0) > 0
pools = [pool(full[lst], "any antibody listing (HPA/Antibodypedia/CPTC; step 05)"), pool(full[rg], "Antibody Registry record"), pool(full[lst | rg], "any antibody listing including the Antibody Registry")]
pd.DataFrame(pools).to_csv(OUT / "antibody_listing_pools.tsv", sep="\t", index=False); S["antibody_listing_pools"] = pools
(OUT / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
