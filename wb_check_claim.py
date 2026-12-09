#!/usr/bin/env python3
"""Sample-aware check of a western-blot identity claim (human cell lines).

Answers two questions an editor can ask about "a band labelled <GENE> in <CELL LINE>", then gives an evidence profile:
 1. Is the claimed protein expressed in that cell line? (Human Protein Atlas cell-line RNA, nTPM, 1,206 lines)
    -> an implausibility score (0-1; HIGHER = less plausible) from a logistic model trained on 230 documented erroneous reports of protein
       expression in cell lines with genetic deletions or mutations (25 protein-cell line combinations; S. David, preprint, Zenodo
       10.5281/zenodo.23498482) against the same proteins in other lines. Leave-one-protein-out AUC ~0.84; the flag threshold flags 10% of claims
       in unselected lines.
    -> the observed/expected RNA ratio (LOWER = less plausible) from a denoising autoencoder trained on all cell lines without the claims.
    -> truncating variants of the gene recorded in Cellosaurus for the line (a loss that leaves the RNA in place, such as the BAX frameshifts of
       Jurkat cells, is invisible to the expression checks); a biallelic variant flags the claim.
 2. Which proteins EXPRESSED in that line could give a band at that mass? (Gaussian MW compatibility x RNA abundance)
 3. The evidence profile, ending with the overall evidence status (contradicted / unverified / consistent, as in the Explorer): mass crowding (incl. a proportional +/-10% window), where the protein runs on SDS-PAGE (PUMBA measured or predicted),
    independent antibody evidence (Human Protein Atlas WB verification, official YCharOS knockout calls) and what to ask the authors for.
It reads the same data files as the Explorer (docs/explorer/data/celllines/), so no download is needed.
This is an evidence-prioritisation aid, NOT a misconduct detector; RNA is not protein.

Masses: by default the human atlas on APPARENT (gel) masses is used (PUMBA measured where available, otherwise predicted; revision_R1/28_apparent_mass_atlas.py);
--mass theoretical uses the theoretical-mass atlas of the manuscript tables. --procan adds a protein-level check (ProCan-DepMapSanger, 949 lines).

Usage:  python3 wb_check_claim.py CASP3 MCF-7 [--mw 32] [--sigma 1] [--top 10] [--mass apparent|theoretical] [--procan]
        python3 wb_check_claim.py --list-lines | grep -i hela
"""
import argparse, re, base64, json, sys
from pathlib import Path
import numpy as np

D = Path(__file__).parent / "docs/explorer/data"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("gene", nargs="?"); ap.add_argument("cell_line", nargs="?")
ap.add_argument("--mw", type=float, default=None, help="band (apparent) mass in kDa; default = where the claimed protein runs (gel mass), or its theoretical mass with --mass theoretical")
ap.add_argument("--tissue", default=None, help="tissue name (Human Protein Atlas tissue consensus, e.g. liver, 'cerebral cortex'): RNA level of the claimed protein there and the same-size proteins most expressed there")
ap.add_argument("--mass", choices=["apparent", "theoretical"], default="apparent", help="mass scale of the atlas (default: apparent gel masses)")
ap.add_argument("--procan", action="store_true", help="also report protein-level detection in the line (ProCan-DepMapSanger; optional second check)")
ap.add_argument("--sigma", type=float, default=1.0); ap.add_argument("--top", type=int, default=10); ap.add_argument("--list-lines", action="store_true")
a = ap.parse_args()
meta = json.loads((D / "celllines/meta.json").read_text()); lines = meta["lines"]
if a.list_lines: print("\n".join(lines)); sys.exit(0)
if not a.gene or not a.cell_line: ap.error("give GENE and CELL_LINE (see --list-lines)")
HF = D / ("human_apparent.json" if a.mass == "apparent" and (D / "human_apparent.json").exists() else "human.json")
H = json.loads(HF.read_text()); P = H["p"]; genes = [g.upper() for g in P["gene"]]; mw = np.array(P["mw"], float); th = np.array(P.get("mwth", P["mw"]), float)
APP = "mwth" in P
u8 = lambda s: np.frombuffer(base64.b64decode(s), dtype=np.uint8); f32 = lambda s: np.frombuffer(base64.b64decode(s), dtype=np.float32)
present, med, mad, loss, Q = u8(meta["hpa_present"]), f32(meta["median_log2"]), f32(meta["mad_log2"]), f32(meta["loss_freq"]), u8(meta["quantiles_u8"]).reshape(-1, 101)
norm = lambda s: s.lower().replace("-", "").replace(" ", "")
low = {norm(l): k for k, l in enumerate(lines)}; k = low.get(norm(a.cell_line))
if k is None:
    near = [l for l in lines if norm(a.cell_line) in norm(l)]
    sys.exit(f"cell line '{a.cell_line}' not found" + (f"; did you mean: {', '.join(near[:10])}" if near else "; see --list-lines"))
if a.gene.upper() not in genes: sys.exit(f"gene {a.gene} not in the human atlas")
i = genes.index(a.gene.upper()); L = np.frombuffer((D / f"celllines/L{k}.bin").read_bytes(), dtype=np.uint8)
PQ = np.linspace(0, 1, 101)
def pct_from_quant(qrow, v):
    q = qrow.astype(float) / 16
    if v <= q[0]: return 0.0
    if v > q[-1]: return 1.0
    j = int(np.searchsorted(q, v, side="left"))
    return float(PQ[j - 1]) if q[j] == q[j - 1] else float(PQ[j - 1] + (PQ[j] - PQ[j - 1]) * (v - q[j - 1]) / (q[j] - q[j - 1]))
M = meta["model"]; q = a.mw if a.mw is not None else mw[i]
bins = sorted(H["bins"], key=lambda b: b["lo"]); prio = next((b["prio"] for b in bins if b["lo"] <= mw[i] < b["hi"]), "n/a")
print(f"Claim: {genes[i]} (" + (f"runs at {mw[i]:.1f} kDa on SDS-PAGE, {'measured' if P['msrc'][i] == 1 else 'predicted'}; theoretical {th[i]:.2f} kDa" if APP else f"{mw[i]:.2f} kDa theoretical") + f") in {lines[k]}; neighbourhood priority ({'gel-mass' if APP else 'theoretical-mass'} atlas): {prio}")
if meta.get("problematic", {}).get(lines[k]):                   # Cellosaurus note, by category
    _pc = meta.get("problematic_category", {}).get(lines[k], "")
    if _pc == "misidentified/contaminated":
        print(f"  CELL LINE WARNING: registered as misidentified or contaminated in Cellosaurus - {meta['problematic'][lines[k]]}")
        print("  A claim in this line may reflect what the cells actually are rather than the blot; ask for STR authentication (a cell-line issue, not evidence about the blot or the authors).")
    else:
        print(f"  Cell-line note ({_pc or 'Cellosaurus'}): {meta['problematic'][lines[k]]}" + (" - the cells are what they are called; only the tumour type is wrong." if _pc == "misclassified" else ""))
LOF = json.loads((D / "celllines/lof.json").read_text()) if (D / "celllines/lof.json").exists() else {"lines": {}}   # Cellosaurus truncating variants (step 73)
lof = LOF["lines"].get(str(k), {}).get(str(i)); flagG = bool(lof and lof[0] == 1)
flag = flagG; which = "genetic loss recorded in Cellosaurus" if flagG else ""
if present[i]:
    v = L[i] / 16; ntpm = 2 ** v - 1; f = [v, pct_from_quant(Q[i], v), (v - med[i]) / mad[i], float(loss[i])]
    z = M["intercept"] + sum(c * (x - m) / s for c, x, m, s in zip(M["coef"], f, M["mean"], M["scale"])); s = 1 / (1 + np.exp(-np.clip(z, -60, 60)))
    flagT = s >= M["flag_threshold"]
    # neural expected-expression check (revision_R1/36_neural_expected_expression.py; label-free): observed vs the level predicted from the rest of the line's transcriptome
    NN = meta.get("nn_expected"); xf = D / f"celllines/X{k}.bin"; res = None
    if NN and xf.exists():
        xv = int(np.frombuffer(xf.read_bytes(), dtype=np.uint8)[i])
        if xv != 255: res = (int(L[i]) - xv) / 16; expn = 2 ** (xv / 16) - 1
    flagN = res is not None and res < NN["threshold_residual_log2"]; flag = flagT or flagN or flagG
    print(f"  RNA in this line: {ntpm:.1f} nTPM (percentile among {len(lines)} lines: {100 * f[1]:.0f}%)")
    print(f"  Implausibility score (trained): {s:.2f} (flag threshold {M['flag_threshold']:.2f}) -> {'flag' if flagT else 'no flag'}")
    cv = M["cv_leave_one_protein_out"]; print(f"    (higher = less plausible; model: held-out AUC {cv['AUC']:.2f}; flags 10% of unselected claims and, with each protein held out, {100 * cv['sensitivity_at_10pct']:.0f}% of the documented protein-cell line combinations)")
    if res is not None:
        print(f"  Neural expected expression in this line: {expn:.1f} nTPM; observed/expected {2 ** res:.2f} (flag below {2 ** NN['threshold_residual_log2']:.2f}) -> {'flag' if flagN else 'no flag'}"
              + (" (borderline: within the 1/16-log2 storage resolution of the threshold)" if abs(res - NN["threshold_residual_log2"]) < 0.0625 else ""))
        print(f"    (denoising autoencoder trained on all HPA cell lines without the documented claims; flags 10% of unselected claims and {100 * NN['sensitivity_at_10pct']:.0f}% of the documented combinations; lower ratio = less plausible)")
    elif NN: print("  Neural expected expression: gene not modelled (little variation across cell lines)")
    which = " + ".join(x for x, f_ in (("trained score", flagT), ("neural expected-expression check", flagN), ("genetic loss recorded in Cellosaurus", flagG)) if f_)
    print(f"  Verdict: {'CHECK: request evidence that the line expresses the protein (KO/KD or positive control) [' + which + ']' if flag else 'no concern from the expression checks'}")
else:
    print("  No Human Protein Atlas RNA data for this protein - expression check unavailable.")
if lof:
    print(f"  Genetic record (Cellosaurus): {lof[1]} -> " + ("biallelic: flag (no full-length protein expected even where RNA is present)" if flagG else "one allele only: no flag (the protein may still be made)"))
    print("    (the documented erroneous claims drew on the same records, so this check is not independently validated; Cellosaurus covers published variants only)")
    if not present[i] and flagG: print("  Verdict: CHECK: request evidence that the line expresses the protein (KO/KD or positive control) [genetic loss recorded in Cellosaurus]")
ntpm_all = 2 ** (L / 16) - 1; d = mw - q; keep = np.abs(d) <= 4 * a.sigma; keep[i] = False
w = np.exp(-0.5 * (d / a.sigma) ** 2) * ntpm_all * keep; tot = w.sum()
if tot > 0:
    p = w[w > 0] / tot; ecn_w = float(np.exp(-(p * np.log(p)).sum())); order = np.argsort(-w)[: a.top]
    wa = np.exp(-0.5 * (d / a.sigma) ** 2) * keep; pa = wa[wa > 0] / wa.sum(); ecn_a = float(np.exp(-(pa * np.log(pa)).sum()))
    print(f"\nBand at {q:.2f} kDa: effective candidate number {ecn_a:.0f} (whole proteome) -> {ecn_w:.0f} (weighted by expression in {lines[k]})")
    print(f"Top {a.top} expressed proteins that could give this band:")
    for j in order:
        if w[j] <= 0: break
        print(f"  {P['gene'][j] or P['acc'][j]:<12} {mw[j]:8.2f} kDa  delta {d[j]:+6.2f}  {ntpm_all[j]:9.1f} nTPM  share {100 * w[j] / tot:5.1f}%")
# evidence profile: separate lines of evidence, not one score
print("\nEvidence profile")
lm = np.log(mw); WIN = (mw >= 0.9 * q) & (mw <= 1.1 * q)              # one +/-10% window for crowding and antibodies (as in the Explorer)
w10 = int(WIN.sum()) - int(WIN[i])                                       # the claimed protein is subtracted only if it lies in the window
dl = lm - np.log(q); kk = np.abs(dl) <= 4 * 0.03; wr = np.exp(-0.5 * (dl[kk] / 0.03) ** 2); pr = wr / wr.sum(); recn = float(np.exp(-(pr * np.log(pr)).sum()))
print(f"  Mass crowding:      neighbourhood {prio}; {w10} other proteins within +/-10% of {q:.1f} kDa; proportional ECN (sigma 3%) {recn:.0f} ({100 * recn / len(mw):.1f}% of the proteome)")
obs = P.get("obs", [0] * len(mw))[i]; pa = P.get("pa", [0] * len(mw))[i]
if obs: _dv = int(round(100 * (obs / th[i] - 1))); mig = f"measured (PUMBA) {obs:.1f} kDa ({_dv:+d}% vs theoretical)".replace("+0%", "0%")
elif pa: mig = f"not measured; predicted ~{pa:.1f} kDa (80% range {P['palo'][i]:.1f}-{P['pahi'][i]:.1f}; sequence-based model, a prediction)"
else: mig = "no migration data (theoretical mass only)"
# PUMBA masses per cell line (the claimed line in brackets) and reproducible additional bands
_pl = P.get("pcl", [""] * len(mw))[i]; _pxb = P.get("pxb", [""] * len(mw))[i]; _bands = []
if obs and _pl:
    _key = lambda x: re.sub(r"[^A-Z0-9]", "", x.upper())
    mig += "; by cell line: " + ", ".join((f"[{n}] {float(v):.1f}" if _key(n) == _key(lines[k]) else f"{n} {float(v):.1f}") for n, v in (x.split(":") for x in _pl.split(";"))) + " kDa ([ ] = the claimed line)"
if obs and _pxb:
    _bands = [(float(m_.group(1)), int(m_.group(2))) for m_ in re.finditer(r"([0-9.]+)\((\d+)\)", _pxb)]
    mig += "; additional reproducible band(s): " + ", ".join(f"{b:.1f} kDa ({n} runs)" for b, n in _bands) + " (a band there can be a form of this protein)"
print(f"  Runs on SDS-PAGE:   {mig}")
if a.mw is not None:
    # each reference tested separately, as in the Explorer: within 10% of the theoretical mass, of the measured/predicted apparent mass, inside the 80% prediction
    # range of a predicted mass, or within 10% of a reproducible additional PUMBA band
    near = lambda x: x > 0 and abs(q / x - 1) <= 0.10; ref = obs or pa
    in_pi = (not obs) and pa > 0 and 0.9 * P["palo"][i] <= q <= 1.1 * P["pahi"][i]
    on_band = bool(obs) and any(near(b) for b, _ in _bands)
    ok = near(th[i]) or near(ref) or in_pi or on_band
    why = ("matches an additional PUMBA band of this protein (+/-10%)" if on_band and not (near(th[i]) or near(ref) or in_pi) else
           "consistent (+/-10%) with the theoretical or reference apparent mass" + (" (80% prediction range used)" if in_pi and not (near(th[i]) or near(ref)) else ""))
    print(f"  Band entered:       {q:.1f} kDa - " + (why if ok else "OUTSIDE +/-10% of the theoretical/reference apparent mass: ask how the band position is explained (modification, processing, isoform, gel %)"))
_tf = Path(__file__).parent / "docs/explorer/data/tissues.json"                 # HPA tissue RNA consensus
if _tf.exists():
    _T = json.loads(_tf.read_text()); _nt = len(_T["tissues"]); _X = np.frombuffer(base64.b64decode(_T["data"]), np.uint8).reshape(-1, _nt)
    if _X.shape[0] == len(mw):
        _v = 2 ** (_X[i] / 16) - 1; _o = np.argsort(-_v)
        print("  Tissue expression:  " + (f"detected (>=1 nTPM) in {int((_v >= 1).sum())} of {_nt} tissues; highest in " + ", ".join(f"{_T['tissues'][k]} ({_v[k]:.1f})" for k in _o[:3]) + " nTPM" if (_v >= 1).any() else "not detected in any HPA tissue (RNA)") + " [HPA tissue consensus; RNA is not protein]")
        if a.tissue:
            _tk = [k for k, t in enumerate(_T["tissues"]) if t.lower() == a.tissue.lower()]
            if not _tk: print(f"  Tissue '{a.tissue}' not found; available: " + ", ".join(_T["tissues"]))
            else:
                _tk = _tk[0]; _ex = 2 ** (_X[:, _tk] / 16) - 1; _w = np.exp(-(mw - q) ** 2 / 2.0) * _ex; _w[i] = 0
                _top = np.argsort(-_w)[:5]; _pw = _w / _w.sum() if _w.sum() > 0 else _w
                print(f"  In {_T['tissues'][_tk]}: {genes[i]} {_ex[i]:.1f} nTPM; most expressed proteins that could give a band at {q:.1f} kDa: " + ", ".join(f"{genes[k]} ({mw[k]:.1f} kDa, {_ex[k]:.0f} nTPM)" for k in _top))
if P.get("abtier"):
    print("  Antibody tier:      " + ["T0 no antibody in Antibodypedia or the Antibody Registry, none WB-tested in HPA/YCharOS", "T1 catalogued, not tested for WB in HPA/YCharOS", "T2 tested for WB without support", "T3 WB-supported at the predicted size (HPA)", "T4 independently validated for WB (HPA enhanced or YCharOS knockout)"][P["abtier"][i]] + " (applies to the protein, not to the antibody used)")
if P.get("pt") and P["pt"][i]:
    _pp = P["pt"][i].split("|"); _lab = dict(N="N-glycosylation", O="O-glycosylation", L="lipidation", U="ubiquitin/SUMO", P="phosphorylation")
    print("  Detected forms:     modification sites " + (", ".join(f"{_lab[x[0]]} {x[1:]}" for x in _pp[0].split(",")) if _pp[0] else "none counted") + "; MS-detected isoforms " + (", ".join(f"{y.split(':')[0]} ({float(y.split(':')[1]):.1f} kDa)" for y in _pp[1].split(";")) if len(_pp) > 1 and _pp[1] else "none") + " [experimental evidence only]")
if P.get("pe") and P["pe"][i]:                                    # UniProt protein existence ('missing proteins' are PE2-PE4)
    _pe = P["pe"][i]; _pet = ["", "evidence at protein level", "evidence at transcript level only", "inferred from homology", "predicted", "uncertain"][_pe]
    print(f"  Protein existence:  UniProt PE{_pe} ({_pet})" + (" - a 'missing protein' (no protein-level evidence): the antibody's specificity needs direct evidence" if 2 <= _pe <= 4 else ""))
if P.get("xr") and P["xr"][i]:                                    # shared HPA antigen (A) or IEDB epitope (E) sequence
    _xs = [x.split(":") for x in P["xr"][i].split(";")]
    print("  Shared sequence:    " + ", ".join(("*" if abs(float(m_) / q - 1) <= 0.10 else "") + f"{g} ({float(m_):.1f} kDa; {'HPA antigen' if 'A' in s_ else ''}{', ' if len(s_) > 1 else ''}{'IEDB epitope' if 'E' in s_ else ''})" for g, m_, s_ in _xs)
          + " (* = within +/-10% of the band; potential, not demonstrated, cross-reactivity)")
elif P.get("xr"):                                                  # state explicitly that the check was made
    print("  Shared sequence:    none found (no other human protein contains an 8-residue stretch of an HPA antigen or IEDB epitope of this protein)")
if "abn" in P:                                                     # antibody availability (Antibodypedia counts via UniProt)
    win = [j for j in np.where(WIN)[0] if j != i]; own = P["abn"][i]
    nab = sum(1 for j in win if P["abn"][j] > 0); nwide = sum(1 for j in win if P["abn"][j] >= 100); rank = 1 + sum(1 for j in win if P["abn"][j] > own)
    mk = sorted(((P["gene"][j] or P["acc"][j], P["abn"][j]) for j in win if P["marker"][j] and P["abn"][j] > 0), key=lambda x: -x[1])
    top = sorted(((P["gene"][j] or P["acc"][j], P["abn"][j]) for j in win), key=lambda x: -x[1])[:5]
    _ox = {}                                                       # other sources when Antibodypedia lists none (Antibody Registry, HPA, CPTC, ABCD)
    if not own and P.get("abx") and P["abx"][i]:
        for _kv in P["abx"][i].split(";"): _ox[_kv.split("=", 1)[0]] = _kv.split("=", 1)[1]
    _oxs = "; ".join(s for s in [(f"{_ox['r']} Antibody Registry record(s) ({', '.join(_ox.get('v', '').split('|'))}; e.g. " + ", ".join("RRID:" + x for x in _ox.get("id", "").split("|") if x) + ")") if _ox.get("r") else "",
                                 (f"Human Protein Atlas {', '.join(_ox['h'].split('|')[:4])}") if _ox.get("h") else "", "CPTC monoclonal" if _ox.get("c") == "1" else "",
                                 "sequenced antibody in ABCD" if _ox.get("a") == "1" else ""] if s)
    print("  Antibodies:         " + (f"{own:,} catalogued for {P['gene'][i]} (rank {rank} when compared with the {len(win):,} proteins within +/-10% of {q:.1f} kDa)" if own else
          (f"no Antibodypedia entry for {P['gene'][i]}; other sources list: {_oxs} - identify the antibody used (supplier, catalogue, RRID) and its validation" if _oxs else
           f"no antibody for {P['gene'][i]} in Antibodypedia, the Antibody Registry, HPA, CPTC or ABCD - identify the antibody used and its validation"))
          + (f"; {P['abr'][i]:,} in the Antibody Registry" if P.get("abr") else "")       # full Registry export (name-based assignment)
          + f"; {nab:,} of {len(win):,} neighbours have >=1 antibody, {nwide:,} have >=100")
    print("                      common markers with antibodies in the window: " + (", ".join(f"{g} ({n:,})" for g, n in mk[:6]) if mk else "none") + "; most antibody-rich neighbours: " + ", ".join(f"{g} ({n:,})" for g, n in top))
if "abt" in P:
    yt = P["ogs"][i] + P["ogl"][i] + P["ogn"][i]
    print(f"  Antibody evidence:  HPA {P['abs'][i]} of {P['abt'][i]} antibodies WB-verified; YCharOS knockout test: " + (f"{yt} antibodies ({P['ogs'][i]} supportive, {P['ogl'][i]} limited, {P['ogn'][i]} not supportive)" if yt else "none") + " [vendor images not used]")
if P.get("kf") and P["kf"][i]:                                     # known cleavage fragments (MEROPS, TopFIND, UniProt; PROTOMAP flag)
    _pm, _fs = P["kf"][i].split("|"); _fr = [(float(x.split(":")[0]), x.split(":")[1]) for x in _fs.split(";")] if _fs else []
    _hit = [m_ for m_, s_ in _fr if abs(m_ / q - 1) <= 0.10]
    print("  Known fragments:    " + (", ".join(("*" if abs(m_ / q - 1) <= 0.10 else "") + f"{m_:.1f} kDa ({s_})" for m_, s_ in _fr) if _fr else "none of >= 10 kDa catalogued")
          + ("; cleaved during apoptosis (PROTOMAP)" if _pm == "P" else "") + " [M = MEROPS, T = TopFIND, U = UniProt; * = within +/-10% of the band]")
    if _hit and abs(q / P["mw"][i] - 1) > 0.10: print("                      the band matches a known fragment of this protein: it may be a genuine cleavage product")
if P.get("abv") is not None:                                       # western-blot-validated antibodies across HPA, YCharOS, ENCODE, PCRP (revision_R1/52c_protein_antibody_categories.py)
    _v = dict(kv.split("=", 1) for kv in P["abv"][i].split(";")) if P["abv"][i] else {}
    if _v: print(f"  WB-validated:       {_v['n']} distinct antibodies (HPA {_v['h']}, YCharOS {_v['y']}, ENCODE {_v['e']}, PCRP {_v['p']}); e.g. " + ", ".join(_v["x"].split("|")[:3]))
    else: print("  WB-validated:       none in HPA, YCharOS, ENCODE or PCRP - ask how the antibody used was validated")
if a.procan:
    import gzip, re
    fp = Path(__file__).parent / "revision_R1/results/30_procan_sample_check/procan_detected_matrix.tsv.gz"
    if not fp.exists(): print("  Protein level:      ProCan file not found (" + str(fp) + ")")
    else:
        with gzip.open(fp, "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t"); acc = P["acc"][i].split("-")[0]; nl = re.sub(r"[^A-Z0-9]", "", lines[k].upper()); val = None
            _lm = fp.parent / "procan_line_map.tsv"                       # lines matched through Cellosaurus (e.g. 786-O = ProCan 786-0)
            if _lm.exists():
                for _r in open(_lm, encoding="utf-8").read().split("\n")[1:]:
                    _f = _r.split("\t")
                    if len(_f) > 3 and _f[1] == "HPA" and _f[0] == lines[k] and _f[3]: nl = _f[3]; break
            if acc in hdr:
                c = hdr.index(acc)
                for row in fh:
                    f_ = row.rstrip("\n").split("\t")
                    if f_[0] == nl: val = f_[c]; break
        if acc not in hdr: print("  Protein level:      protein not quantified anywhere in ProCan (no protein-level check possible)")
        elif val is None: print(f"  Protein level:      {lines[k]} is not among the ProCan cell lines")
        else: print(f"  Protein level:      ProCan (Goncalves et al. 2022): " + ("quantified in this line" if val == "1" else "NOT quantified or in the lowest 10% of its levels in this line - an optional second flag; MS misses low-abundance proteins, so absence is not proof"))
# overall evidence status: the same decision table as 'Layers at a glance' in the Explorer, not a score
_why = []
if a.mw is not None and not ok: _why.append("band position")
if flag: _why.append("sample (" + which + ")")
_unv = []
if P.get("abtier") and P["abtier"][i] <= 2: _unv.append(f"antibody tier T{P['abtier'][i]}")
if P.get("pe") and P["pe"][i] and 2 <= P["pe"][i] <= 4: _unv.append(f"protein existence PE{P['pe'][i]}")
_st = ("CONTRADICTED - " + " and ".join(_why) + (" contradict" if len(_why) > 1 else " contradicts") + " the claim" if _why else
       "UNVERIFIED - " + ", ".join(_unv) + " (no antibody supported for western blotting, or no protein-level evidence)" if _unv else
       "consistent - no layer calls for specific evidence")
print("  Overall status:     " + _st + ("" if a.mw is not None else " [band position not tested: give --mw]") + ("" if present[i] else " [no sample check: no RNA data]"))
print("  Ask for:            uncropped blot with ladder; band mass labelled; antibody catalogue/clone and RRID; knockout/knockdown or orthogonal specificity control;")
print("                      positive/negative control lysates; number of replicates")
print("\nEvidence-prioritisation aid only - not evidence of misidentification or misconduct.")
