"""Step 6: export compact JSON datasets for the static, browser-only WB-IntegrityAtlas Explorer.

One JSON file per dataset, stored as columnar arrays (small and gzip-friendly).
Outputs: <github>/docs/explorer/data/
"""
import sys, json, gzip; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_pipeline import *
EXP = GH / "docs/explorer/data"; EXP.mkdir(parents=True, exist_ok=True)
ABV_NOTE = ("Western-blot-validated antibodies per protein, each antibody counted once across sources: Human Protein Atlas western blot "
            "'supported' or 'enhanced' (v26), YCharOS knockout tests 'supportive' (Only Good Antibodies), ENCODE immunoblot or IP-western characterisations reviewed as "
            "compliant (major band within 20% of the predicted size and >50% of the signal; Landt et al. 2012), and PCRP monoclonals positive by immunoblot "
            "(Venkataraman et al. 2018). Validation in another laboratory's lysate does not validate the antibody used in a given study.")


def abv_string(r):
    """Compact per-protein string for the Explorer: counts by source and up to five example antibodies (knockout- or ENCODE-tested first)."""
    if not r.wb_validated_distinct: return ""
    labs = [x for x in str(r.wb_validated_labels or "").split(";") if x]
    order = {"ycharos": 0, "encode": 1, "pcrp": 2, "hpa": 3}
    labs.sort(key=lambda x: order.get(x.split(":")[0], 9))
    ex = "|".join(x.split(":", 1)[0].upper().replace("YCHAROS", "YCharOS") + " " + x.split(":", 1)[1].replace("|", "/").replace(";", ",") for x in labs[:5])
    return f"n={int(r.wb_validated_distinct)};h={int(r.wb_hpa)};y={int(r.wb_ycharos)};e={int(r.wb_encode)};p={int(r.wb_pcrp)};x={ex}"


KF_NOTE = ("Known fragments: masses of fragments of at least 10 kDa and at least 10% lighter than the full-length protein, from physiological "
           "cleavages in MEROPS (M), cleavages and N-/C-termini in TopFIND (T) and processed chains or propeptides in UniProt (U); a protein cleaved during apoptosis in PROTOMAP "
           "(Dix et al. 2008) is flagged. Fragment masses within 0.5 kDa are merged. Reproducible lower PUMBA bands matched such a fragment (within 10%) more often than expected by "
           "chance (49 of 88 against 36). Most cleavages are not catalogued, so the absence of a known fragment does not exclude one.")


def kf_strings(res):
    """Per-protein known-fragment string for the Explorer, e.g. 'P|25.7:MT;19.7:U' (P = PROTOMAP apoptotic cleavage); at most 25 masses, heaviest first."""
    import pandas as pd
    F = pd.read_csv(res / "54_limitation_resources/cleavage_fragments_human.tsv.gz", sep="\t")
    F = F[(F.frag_kda >= 10) & (F.fraction <= 0.9)].copy()
    F["s"] = F.source.map(lambda s: "M" if s.startswith("MEROPS") else "T" if s.startswith("TopFIND") else "U")
    K = pd.read_csv(res / "54_limitation_resources/protein_known_fragments.tsv", sep="\t")
    pm = set(K.accession[K.protomap_apoptotic_cleavage.astype(bool)])
    out = {}
    for acc, g in F.sort_values("frag_kda", ascending=False).groupby("accession"):
        groups = []
        for m, s in zip(g.frag_kda, g.s):
            if groups and abs(groups[-1][0] - m) <= 0.5: groups[-1][1].add(s)
            else: groups.append([m, {s}])
        out[acc] = ("P|" if acc in pm else "|") + ";".join(f"{m:.1f}:{''.join(sorted(s))}" for m, s in groups[:25])
    for acc in pm:
        out.setdefault(acc, "P|")
    return out


ABX_NOTE = ("Other antibody sources, searched only for proteins with no Antibodypedia entry: Antibody Registry records (RRIDs; antibodyregistry.org search API) whose "
            "target is the protein's UniProt accession or gene symbol; Human Protein Atlas v26 antibodies (sold as Atlas Antibodies); CPTC monoclonal antibodies and ABCD sequenced "
            "antibodies (UniProt cross-references). Listing is not validation.")
cases = {}
datasets = []
for sp, info in SPECIES.items():
    df = load_atlas(sp)
    datasets.append((sp, sp, "Reference proteome as analysed in the manuscript", df))
sp_only = pd.read_csv(RES / "04_proteome_definition/mouse_swissprot_only_protein_atlas.csv") if (RES / "04_proteome_definition/mouse_swissprot_only_protein_atlas.csv").exists() else None
if sp_only is not None: datasets.append(("mouse_swissprot", "mouse", "Mouse, Swiss-Prot (reviewed) entries only (sensitivity analysis)", sp_only))
# human atlas on the apparent (gel) mass: PUMBA where reproducibly measured, otherwise predicted (code/28); listed first as the Explorer default
_ap = pd.read_csv(RES / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t")
_h = load_atlas("human").reset_index(drop=True); assert (_h.accession.astype(str).to_numpy() == _ap.accession.astype(str).to_numpy()).all()
_h["mw_theoretical_kda"] = _h.mw_kda; _h["mw_kda"] = _ap.apparent_kda.to_numpy(float); _h["mw_effective_candidate_number"] = _ap.ecn_apparent.to_numpy(float)
_h["mass_source"] = _ap.apparent_source.to_numpy()
datasets.insert(0, ("human_apparent", "human", "Apparent (gel) mass: measured on SDS-PAGE (PUMBA) where available, otherwise predicted - default", _h))
label = {"human": "Homo sapiens", "chicken": "Gallus gallus", "cow": "Bos taurus", "fruitfly": "Drosophila melanogaster", "mouse": "Mus musculus", "yeast": "Saccharomyces cerevisiae"}
index = []
for key, sp, desc, df in datasets:
    df = df.copy()
    if "mw_effective_candidate_number" not in df: df = add_continuous(df)
    t, d = bin_table(df); t["score"] = score(t); t["prio"] = classify(t.score)
    df["binidx"] = np.floor(df.mw_kda / 2).astype(int); bmap = {b: i for i, b in enumerate(t.bin)}
    bins = []
    for _, r in t.iterrows():
        g = df[df.binidx == r.bin]
        mk = sorted(g.loc[g.is_marker.astype(str).str.lower() == "true", "gene_primary"].dropna().astype(str).unique().tolist())
        bins.append(dict(lo=float(r.start), hi=float(r.end), N=int(r.N), M=int(r.M), S=int(r.S), F=int(r.F), score=round(float(r.score), 2), prio=str(r.prio), markers=mk))
    fam = df.families.fillna("").astype(str)
    extra = {}
    if sp == "human" and key in ("human", "human_apparent"):
        # family tags from the whole-word patterns (configs/human_family_patterns_wordboundary.tsv; see code/21), while neighbourhood
        # scores and classes stay those of the manuscript; gene aliases (NCBI gene_info synonyms and designations) allow searching by common names
        import re
        fp = pd.read_csv(GH / "configs/human_family_patterns_wordboundary.tsv", sep="\t"); txt = df.gene_primary.fillna("").astype(str) + " " + df.protein_name.fillna("").astype(str)
        hits = [[] for _ in range(len(df))]
        for _, r in fp.iterrows():
            for i in np.where(txt.str.contains(re.compile(r.regex, re.I)).to_numpy())[0]: hits[i].append(r.family)
        fam = pd.Series(["; ".join(sorted(set(x))) for x in hits])
        gi = pd.read_csv(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", sep="\t", usecols=["Symbol", "Synonyms", "description", "Other_designations"]).fillna("")
        gi = gi.drop_duplicates("Symbol").set_index(gi.drop_duplicates("Symbol").Symbol.str.upper())
        COMMON = {"ACTB": "beta-actin|b-actin", "TUBA1B": "alpha-tubulin", "TUBB": "beta-tubulin", "CDKN2A": "p16INK4a|p16", "CDKN1A": "p21Cip1|p21", "CDKN1B": "p27Kip1|p27", "MAPK3": "ERK1|p44 MAPK", "MAPK1": "ERK2|p42 MAPK", "HSPB1": "Hsp27", "CASP3": "caspase-3", "CDH1": "E-cadherin", "CDH2": "N-cadherin", "CDH5": "VE-cadherin", "MAP2K1": "MEK1", "MAP2K2": "MEK2", "MAPK14": "p38|p38alpha", "MAPK8": "JNK1", "AKT1": "AKT|PKB", "HSP90AA1": "Hsp90|Hsp90alpha", "HSPA1A": "Hsp70", "VIM": "vimentin", "LMNB1": "lamin B1", "VDAC1": "VDAC", "TFRC": "transferrin receptor|CD71", "PCNA": "PCNA", "CTNNB1": "beta-catenin", "TP53": "p53", "BCL2": "Bcl-2", "BAX": "Bax", "PTEN": "PTEN", "STAT3": "STAT3", "NFE2L2": "Nrf2", "RELA": "p65|NF-kB p65"}
        def alias(gsym):
            g = str(gsym).upper()
            if g not in gi.index: return COMMON.get(g, "")
            r = gi.loc[g]; a = "|".join(x for x in [COMMON.get(g, ""), r.Synonyms.replace("-", "-") if r.Synonyms != "-" else "", r.description, r.Other_designations if r.Other_designations != "-" else ""] if x)
            return a[:240]
        extra["alias"] = [alias(x) for x in df.gene_primary.fillna("")]
        extra["fam_note"] = "family tags shown use word-boundary-corrected patterns; neighbourhood scores and classes are those of the manuscript"
    payload = dict(key=key, species=label[sp], description=desc, n=len(df), weights=dict(density=0.05, marker=5.0, signalling=1.5, family=0.75, cap=400), thresholds=dict(elevated_pctile=75, high_pctile=90),
                   bins=bins, p=dict(acc=df.accession.tolist(), gene=df.gene_primary.fillna("").astype(str).tolist(), name=[str(x)[:70] for x in df.protein_name.fillna("")], mw=[round(float(x), 6) for x in df.mw_kda],
                                      ecn=[int(round(x)) for x in df.mw_effective_candidate_number], marker=[int(str(x).lower() == "true") for x in df.is_marker], sig=[int(str(x).lower() == "true") for x in df.is_signaling_prefix], fam=fam.tolist(), **{k: v for k, v in extra.items() if k == "alias"}))
    if "fam_note" in extra: payload["fam_note"] = extra["fam_note"]
    if key == "human_apparent":
        payload["mass_basis"] = "apparent"; payload["p"]["mwth"] = [round(float(x), 6) for x in df.mw_theoretical_kda]
        payload["p"]["msrc"] = [1 if str(x).startswith("measured") else 2 for x in df.mass_source]      # 1 = measured (PUMBA), 2 = predicted
        payload["mass_note"] = "Masses are apparent SDS-PAGE (gel) masses: measured by PUMBA gel-slice LC-MS/MS (Mylonas et al. 2023) for 7,648 proteins, predicted from sequence and annotation for the rest (gradient boosting averaged with a neural network that reads a protein-language-model (ESM-2) summary of each sequence; cross-validated: 84% within 10% of the measured mass). Neighbourhood scores and classes are recomputed on this scale. The gel scale depends on the gel system and calibration (PUMBA is MS-calibrated; marker ladders read up to ~25% higher between 30 and 100 kDa), so treat positions as approximate. The theoretical-mass atlas of the manuscript tables is the 'human' dataset."
    # reference values computed in Python, used to check the JavaScript implementation
    m = df.mw_kda.to_numpy(float); payload["reference_checks"] = {f"ecn_sigma1_at_{q}": float(ecn_at([q], m, 1.0)[0]) for q in (12.0, 36.0, 42.0, 45.7, 100.0)}
    payload["reference_checks"].update({f"window_count_pm2_at_{q}": int(((m >= q - 2) & (m <= q + 2)).sum()) for q in (12.0, 36.0, 42.0, 45.7, 100.0)})
    # observed SDS-PAGE mass from PUMBA (Mylonas et al. 2023; PRIDE PXD026750; CC0) where reproducibly measured (>=3 runs, log10 SD <= 0.05); 0 = not measured
    if sp in ("human", "mouse"):
        pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pu = pu[(pu.organism == sp) & (pu.n_runs >= 3) & (pu.log10_sd <= 0.05)]
        om = dict(zip(pu.accession.astype(str), pu.apparent_mw_kda_median)); payload["p"]["obs"] = [round(float(om.get(str(a), 0.0)), 1) for a in df.accession]
        payload["obs_note"] = "Observed SDS-PAGE mass: PUMBA gel-slice LC-MS/MS (Mylonas et al. 2023, J Mol Biol 435:167933; PRIDE PXD026750; " + ("HeLa, HEK293, HCT116, U2OS, K562" if sp == "human" else "NIH3T3") + "); MS-calibrated scale, compressed above ~100 kDa."
    # reference values for the proportional tolerance (Gaussian on ln MW, sigma = 3% of the mass; code/24 section C)
    lm = np.log(m); payload["reference_checks"].update({f"ecnrel3_at_{q}": float(ecn_at([np.log(q)], lm, 0.03)[0]) for q in (12.0, 36.0, 45.7, 100.0)})
    if sp == "human" and key in ("human", "human_apparent"):
        # predicted apparent SDS-PAGE mass (sequence/annotation model trained on PUMBA; code/24 section F), shown only where PUMBA has no measurement;
        # the predictor is the one recorded in the step-28 summary (neural = model selected in step 35, ESM-2 protein language model plus features)
        apparent_summary = json.loads((RES / "28_apparent_mass_atlas/summary.json").read_text()); PRED = apparent_summary.get("apparent_predictor", "gbm")
        pfile = RES / ("35_neural_migration_model/F_predicted_apparent_mass_human_neural.tsv.gz" if PRED == "neural" else "24_migration_classes/F_predicted_apparent_mass_human.tsv.gz")
        pr = pd.read_csv(pfile, sep="\t").set_index("accession")
        payload["p"]["pa"] = [round(float(pr.pred_apparent_kda.get(a, 0.0)), 1) for a in df.accession]
        payload["p"]["palo"] = [round(float(pr.pred_lo80_kda.get(a, 0.0)), 1) for a in df.accession]
        payload["p"]["pahi"] = [round(float(pr.pred_hi80_kda.get(a, 0.0)), 1) for a in df.accession]
        if PRED == "neural":
            neural_summary = json.loads((RES / "35_neural_migration_model/summary.json").read_text()); rb = [r for r in neural_summary["table"] if r["key"] == neural_summary["best_model"]][0]
            pname = neural_summary["best_model_name"].replace("ensemble: gradient boosting", "gradient boosting").replace(" (deployed until now)", "")
            payload["pa_note"] = (f"Predicted apparent mass: {pname} (ESM-2 = a protein language model, a neural network trained on millions of protein sequences; "
                                  f"its 480-number summary of each sequence is an input) predicting log2(observed/theoretical), trained on 7,648 PUMBA proteins; grouped cross-validation: "
                                  f"{rb['pct_within10_theoretical']:.0f}% -> {rb['pct_within10_predicted']:.0f}% of proteins within 10% of the observed mass; range = 80% prediction interval. A prediction, not a measurement.")
        else:
            payload["pa_note"] = "Predicted apparent mass: gradient-boosting model of log2(observed/theoretical) on sequence and UniProt annotation features, trained on 7,648 PUMBA proteins; cross-validated, 63% -> 80% of proteins within 10% of the observed mass; range = 80% prediction interval. A prediction, not a measurement."
        PA_PCT = round(rb["pct_within10_predicted"]) if PRED == "neural" else 80
        if "mass_note" in payload:
            payload["mass_note"] = payload["mass_note"].replace("(cross-validated: 80% within 10%", f"({'gradient boosting averaged with a neural network that reads a protein-language-model (ESM-2) summary of each sequence; ' if PRED == 'neural' else ''}cross-validated: {PA_PCT}% within 10%")
        # antibody evidence: HPA v26 western-blot verification (proteinatlas.xml) and YCharOS knockout-cell characterisation (Ayoubi et al. 2023 and later reports)
        ab = pd.read_csv(REV / "inputs/antibody_groundtruth/wb_validated_antibody_targets.tsv", sep="\t"); hp = ab[ab.source.str.startswith("HPA")]
        hs = dict(zip(hp.uniprot_accession.astype(str), hp.n_antibodies_with_WB)); ht = dict(zip(hp.uniprot_accession.astype(str), hp.n_antibodies_wb_tested))
        payload["p"]["abs"] = [int(hs.get(str(a), 0) or 0) for a in df.accession]; payload["p"]["abt"] = [int(ht.get(str(a), 0) or 0) for a in df.accession]
        # official YCharOS western-blot calls from the Only Good Antibodies data feed (onlygoodantibodies.co.uk, CC BY 4.0; inputs/antibody_manual/oga)
        og = pd.read_csv(REV / "inputs/antibody_manual/oga/oga_antibodies_flat.tsv", sep="\t"); og = og[og.oga_support_WB != "not_tested"]; og["g"] = og.gene.astype(str).str.upper()
        cnt = lambda v: og[og.oga_support_WB == v].groupby("g").size().to_dict()
        os_, ol_, on_ = cnt("supportive"), cnt("limited_support"), cnt("not_supportive"); gU = df.gene_primary.fillna("").astype(str).str.upper()
        payload["p"]["ogs"] = [int(os_.get(g, 0)) for g in gU]; payload["p"]["ogl"] = [int(ol_.get(g, 0)) for g in gU]; payload["p"]["ogn"] = [int(on_.get(g, 0)) for g in gU]
        # catalogued commercial antibodies per protein (Antibodypedia counts via UniProt cross-references; code/41), PUMBA masses per cell line and additional bands (code/42)
        aa = pd.read_csv(RES / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t"); an = dict(zip(aa.accession.astype(str), aa.antibodies))
        payload["p"]["abn"] = [int(an.get(str(a), 0)) for a in df.accession]
        payload["abn_note"] = ("Catalogued commercial antibodies: Antibodypedia counts (Björling & Uhlén 2008) from UniProt cross-references, downloaded 30 Nov 2026; all applications, "
                               "not only western blot. Proteins with many antibodies, and common markers in particular, are the ones whose antibodies are most likely at hand in a laboratory; "
                               "in documented relabelling cases the source protein had a median of 2,248 antibodies against about 161 for random proteins of the same mass.")
        # other antibody sources for proteins with no Antibodypedia entry (Antibody Registry, HPA, CPTC, ABCD; code/51a, 51b)
        other_sources_file = RES / "51_other_antibody_sources/protein_other_antibody_sources.tsv"
        if other_sources_file.exists():
            ax = dict(zip(*pd.read_csv(other_sources_file, sep="\t", dtype=str).fillna("")[["accession", "abx"]].T.values))
            payload["p"]["abx"] = [str(ax.get(str(a), "")) for a in df.accession]
            payload["abx_note"] = ABX_NOTE
        # Antibody Registry records for every protein (full export of 2 Dec 2026, assigned by antibody name; code/57)
        registry_file = RES / "57_antibody_registry/protein_registry_antibodies.tsv"
        if registry_file.exists():
            ar = pd.read_csv(registry_file, sep="\t").set_index("accession").registry_antibodies
            payload["p"]["abr"] = [int(ar.get(a, 0)) for a in df.accession]
            payload["abr_note"] = ("Antibody Registry records (full export of 2 Dec 2026, about 2.7 million RRIDs) assigned to the protein from the antibody name "
                                   "(gene symbol or unique synonym; 95% of assignments agree with the Registry's curated targets); records naming a non-human target are excluded.")
        # known cleavage fragments (MEROPS, TopFIND, UniProt processing; PROTOMAP flag; code/54a)
        if (RES / "54_limitation_resources/cleavage_fragments_human.tsv.gz").exists():
            kf = kf_strings(RES); payload["p"]["kf"] = [kf.get(str(a), "") for a in df.accession]; payload["kf_note"] = KF_NOTE
        # western-blot-validated antibodies per protein (HPA, YCharOS, ENCODE, PCRP; code/52c)
        validation_file = RES / "52_antibody_validation_datasets/protein_antibody_categories.tsv"
        if validation_file.exists():
            C52 = pd.read_csv(validation_file, sep="\t", dtype={"accession": str}); av = {r.accession: abv_string(r) for r in C52.itertuples()}
            payload["p"]["abv"] = [av.get(str(a), "") for a in df.accession]
            payload["abv_note"] = ABV_NOTE
        pb = pd.read_csv(RES / "42_pumba_bands/protein_bands_per_cell_line.tsv", sep="\t").fillna("")
        pl, px = dict(zip(pb.accession.astype(str), pb.per_line)), dict(zip(pb.accession.astype(str), pb.extra_bands))
        payload["p"]["pcl"] = [str(pl.get(str(a), "")) for a in df.accession]; payload["p"]["pxb"] = [str(px.get(str(a), "")) for a in df.accession]
        # UniProt protein existence (PE1 = protein level; PE2-4 = 'missing proteins' of the Human Proteome Project; step 44)
        pe_ = pd.read_csv(RES / "44_missing_proteins/protein_existence.tsv", sep="\t"); pm_ = dict(zip(pe_.accession.astype(str), pe_.pe))
        payload["p"]["pe"] = [int(pm_.get(str(a), 0)) for a in df.accession]
        payload["pe_note"] = ("UniProt protein existence: PE1 evidence at protein level; PE2 transcript level; PE3 homology; PE4 predicted; PE5 uncertain. PE2-PE4 proteins are the "
                              "Human Proteome Project's 'missing proteins' (Baker et al. 2017, Nat Commun 8:14271): never confirmed at the protein level.")
        # proteins sharing an identical 8-residue stretch with an HPA antigen of this protein, or containing an IEDB-mapped epitope of it (steps 45, 45b)
        xr_ = {}
        fx1, fx2 = RES / "45_immunogen_cross_reactivity/antibody_offtarget_links.tsv.gz", RES / "45_immunogen_cross_reactivity/iedb_epitope_links.tsv.gz"
        gacc = df.groupby(df.gene_primary.fillna("").str.upper()).accession.apply(list).to_dict()
        if fx1.exists():
            l1 = pd.read_csv(fx1, sep="\t").groupby(["target_gene", "offtarget_gene", "offtarget_mass_kda"]).shared_8mers.sum().reset_index()
            for r in l1.itertuples():
                for a in gacc.get(str(r.target_gene).upper(), []): xr_.setdefault(a, {}).setdefault(r.offtarget_gene, [r.offtarget_mass_kda, 0, ""])[1] += int(r.shared_8mers)
            for a in xr_:
                for g in xr_[a]: xr_[a][g][2] = "A"
        if fx2.exists():
            l2 = pd.read_csv(fx2, sep="\t")
            for r in l2.itertuples():
                d_ = xr_.setdefault(r.source_accession, {}).setdefault(r.other_gene, [r.other_mass_kda, 0, ""]); d_[1] += 1; d_[2] = "".join(sorted(set(d_[2] + "E")))
        payload["p"]["xr"] = [";".join(f"{g}:{v[0]:.1f}:{v[2]}" for g, v in sorted(xr_.get(a, {}).items(), key=lambda kv: -kv[1][1])[:6] if g) for a in df.accession]
        payload["xr_note"] = ("Shared sequence: proteins with an identical eight-residue stretch of a Human Protein Atlas antigen of this protein (A) or containing an IEDB-mapped linear epitope of "
                              "it (E); masses theoretical. Potential, not demonstrated, cross-reactivity; commercial antibodies with unknown immunogens are not covered.")
        # antibody-evidence tier (step 47) and experimentally supported PTMs / MS-detected isoforms (step 48)
        tiers_file, ptm_file = RES / "47_antibody_tiers/protein_antibody_tiers.tsv", RES / "48_isoforms_ptms/protein_ptm_isoform_evidence.tsv"
        if tiers_file.exists():
            tiers = dict(zip(*pd.read_csv(tiers_file, sep="\t")[["accession", "tier"]].T.values)); payload["p"]["abtier"] = [int(str(tiers.get(a, "T0"))[1]) for a in df.accession]
            payload["abtier_note"] = ("Antibody-evidence tier: 0 none catalogued; 1 catalogued only; 2 tested for western blot without support; 3 supported at the predicted size (HPA); "
                                      "4 independently validated (HPA enhanced validation or YCharOS knockout).")
        if ptm_file.exists():
            ptm = pd.read_csv(ptm_file, sep="\t").fillna("").set_index("accession")
            def _pt(a):
                if a not in ptm.index: return ""
                r = ptm.loc[a]; parts = [f"{k}{int(r[c])}" for k, c in (("N", "n_N_glyc"), ("O", "n_O_glyc"), ("L", "n_lipid"), ("U", "n_ubl"), ("P", "n_phospho")) if float(r[c] or 0) > 0]
                iso = str(r.get("detected_isoforms", "")) if "detected_isoforms" in ptm.columns else ""
                return ",".join(parts) + ("|" + iso if iso else "")
            payload["p"]["pt"] = [_pt(a) for a in df.accession]
            payload["pt_note"] = ("Experimentally supported modification sites (UniProt; ECO:0000269 or ECO:0007744 only): N N-glycosylation, O O-glycosylation, L lipidation, "
                                  "U ubiquitin/SUMO conjugation, P phosphorylation; after '|': isoforms detected by mass spectrometry in PeptideAtlas build 607 (canonical or noncore-canonical, at least two distinct peptides) with theoretical mass in kDa.")
        payload["pcl_note"] = ("PUMBA per cell line: median apparent mass of the main peak in each of HCT116, HEK293, HeLa, K562 and U2OS; additional bands: secondary peaks (>= 30% of the main "
                               "peak) recurring within 10% in at least two of the 15 runs, given as mass(number of runs); such a band is a documented form of the protein (cleavage, processing, modification or isoform).")
        payload["ab_note"] = "HPA: Human Protein Atlas v26 antibodies with western-blot verification 'supported' or 'enhanced' (band at the predicted size, +/-20%) out of those tested. YCharOS: official western-blot calls for antibodies tested in parental versus knockout cells (supportive / limited support / not supportive; Only Good Antibodies data feed, onlygoodantibodies.co.uk, CC BY 4.0; YCharOS notes that its WB criteria are being re-evaluated). Vendor datasheet images are not used (cf. Leslie, Science 2026)."
    s = json.dumps(payload, separators=(",", ":")); (EXP / f"{key}.json").write_text(s)
    LBL = {"human_apparent": "Human - gel (apparent) mass [default]", "human": "Human - theoretical mass (manuscript tables)", "mouse_swissprot": "Mouse - Swiss-Prot only"}
    index.append(dict(key=key, species=label[sp], label=LBL.get(key, label[sp] + " - theoretical mass"), description=desc, n=len(df), file=f"data/{key}.json", bytes=len(s)))
    print(key, len(df), round(len(s) / 1e6, 2), "MB", flush=True)
(EXP / "index.json").write_text(json.dumps(index, indent=1)); print("done")
