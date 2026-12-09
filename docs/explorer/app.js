/* WB-IntegrityAtlas Explorer - vanilla JS, no dependencies.
   Core maths are in the UMD-style block below so node can require() them. */
(function (root) {
'use strict';

/* ---------------- core calculations (no DOM) ---------------- */
function lowerBound(arr, x) { // first index with arr[i] >= x
  var lo = 0, hi = arr.length;
  while (lo < hi) { var m = (lo + hi) >> 1; if (arr[m] < x) lo = m + 1; else hi = m; }
  return lo;
}
function upperBound(arr, x) { // first index with arr[i] > x
  var lo = 0, hi = arr.length;
  while (lo < hi) { var m = (lo + hi) >> 1; if (arr[m] <= x) lo = m + 1; else hi = m; }
  return lo;
}
/* Sorted index: order[k] = original index of k-th lightest protein; sm = sorted masses. */
function buildIndex(mw) {
  var n = mw.length, order = new Array(n), i;
  for (i = 0; i < n; i++) order[i] = i;
  order.sort(function (a, b) { return mw[a] - mw[b] || a - b; });
  var sm = new Float64Array(n);
  for (i = 0; i < n; i++) sm[i] = mw[order[i]];
  return { order: order, sm: sm };
}
/* ECN at query mass q: Gaussian weights, cutoff 4*sigma, ECN=exp(H). 0 if empty. */
function ecnAt(sm, q, sigma) {
  var cut = 4 * sigma;
  var a = lowerBound(sm, q - cut), b = upperBound(sm, q + cut);
  if (b <= a) return 0;
  var i, d, w, sw = 0, swl = 0, ws = new Float64Array(b - a);
  for (i = a; i < b; i++) {
    d = (sm[i] - q) / sigma; w = Math.exp(-0.5 * d * d);
    ws[i - a] = w; sw += w;
  }
  if (!(sw > 0)) return 0;
  var H = 0, p;
  for (i = 0; i < ws.length; i++) { p = ws[i] / sw; if (p > 0) H -= p * Math.log(p); }
  return Math.exp(H);
}
/* Hard-window count: |M - q| <= delta. */
function windowCount(sm, q, delta) {
  return upperBound(sm, q + delta) - lowerBound(sm, q - delta);
}
/* ECN landscape on a regular grid (step kDa) from 0 to maxMw. */
function ecnLandscape(sm, sigma, maxMw, step) {
  var n = Math.floor(maxMw / step) + 1, xs = new Float64Array(n), ys = new Float64Array(n);
  for (var i = 0; i < n; i++) { xs[i] = i * step; ys[i] = ecnAt(sm, xs[i], sigma); }
  return { xs: xs, ys: ys };
}
/* Bin containing mass q (bins sorted by lo; returns null if none). */
function findBin(bins, q) {
  var lo = 0, hi = bins.length - 1;
  while (lo <= hi) {
    var m = (lo + hi) >> 1, b = bins[m];
    if (q < b.lo) hi = m - 1; else if (q >= b.hi) lo = m + 1; else return b;
  }
  return null;
}
/* Audit-burden score (shown for reference; bins carry the precomputed value). */
function auditScore(w, N, M, S, F) {
  return w.density * Math.min(N, w.cap) + w.marker * M + w.signalling * S + w.family * F;
}
/* Points contributed by each term of the audit-burden score (Eq. 1) and the largest ('leading') term of a neighbourhood. */
function scoreTerms(w, b) {
  w = w || { density: 0.05, marker: 5.0, signalling: 1.5, family: 0.75, cap: 400 };
  var t = [['protein density', w.density * Math.min(b.N, w.cap)], ['common markers', w.marker * b.M], ['signalling proteins', w.signalling * b.S], ['protein families', w.family * b.F]];
  var top = t[0]; for (var k = 1; k < t.length; k++) if (t[k][1] > top[1]) top = t[k];
  return { terms: t, top: top[0], topPts: top[1] };
}
/* Nearest k proteins to q: returns [{i:origIndex, d:signed delta}] sorted by |d|. */
function nearest(idx, q, k) {
  var sm = idx.sm, n = sm.length, r = lowerBound(sm, q), l = r - 1, out = [];
  while (out.length < k && (l >= 0 || r < n)) {
    if (r >= n || (l >= 0 && q - sm[l] <= sm[r] - q)) { out.push({ i: idx.order[l], d: sm[l] - q }); l--; }
    else { out.push({ i: idx.order[r], d: sm[r] - q }); r++; }
  }
  return out;
}
/* Protein search: gene exact, gene prefix, accession exact/prefix, name substring. */
/* Normalise for matching: lower case, Greek beta/alpha spelled out, punctuation and spaces removed ("Caspase 3" = "caspase-3"). */
function norm(s) { return String(s || '').toLowerCase().replace(/β/g, 'beta').replace(/α/g, 'alpha').replace(/[^a-z0-9]/g, ''); }
function searchProteins(p, text, limit) {
  var q = text.trim().toLowerCase(), qn = norm(text); if (!q || !qn) return [];
  var n = p.mw.length, buckets = [[], [], [], [], [], [], []], seen = {}, i, g, a, nm, al;
  for (i = 0; i < n; i++) {
    g = (p.gene[i] || '').toLowerCase(); a = (p.acc[i] || '').toLowerCase(); nm = norm(p.name[i]);
    al = p.alias ? (p.alias[i] || '').split('|').map(norm) : [];
    var r = g === q ? 0 : a === q ? 1 : al.indexOf(qn) >= 0 ? 2 : g.indexOf(q) === 0 ? 3 : (qn.length >= 3 && nm.indexOf(qn) >= 0) ? 4 :
      (qn.length >= 4 && al.some(function (x) { return x.indexOf(qn) >= 0; })) ? 5 : (q.length >= 4 && a.indexOf(q) === 0) ? 6 : -1;
    if (r >= 0) buckets[r].push(i);
  }
  var out = [];
  for (var b = 0; b < buckets.length && out.length < limit; b++)
    for (i = 0; i < buckets[b].length && out.length < limit; i++) if (!seen[buckets[b][i]]) { seen[buckets[b][i]] = 1; out.push(buckets[b][i]); }
  return out;
}

/* ---------- Sample check (human, cell lines) ---------- */
var PQ = []; for (var _k = 0; _k <= 100; _k++) PQ.push(_k / 100);
/* Fraction of cell lines with expression below v, from 101 quantiles (uint8 = 16*log2(nTPM+1)); identical to the python export. */
function pctFromQuant(qrow, v) {
  var q = [], i; for (i = 0; i < qrow.length; i++) q.push(qrow[i] / 16);
  if (v <= q[0]) return 0; if (v > q[q.length - 1]) return 1;
  var k = lowerBound(q, v); // q[k-1] < v <= q[k]
  if (q[k] === q[k - 1]) return PQ[k - 1];
  return PQ[k - 1] + (PQ[k] - PQ[k - 1]) * (v - q[k - 1]) / (q[k] - q[k - 1]);
}
/* Claim features (log2 expression in the line, within-gene percentile, robust z, loss frequency) and model score. */
function claimFeatures(v, qrow, med, mad, loss) { return [v, pctFromQuant(qrow, v), (v - med) / mad, loss]; }
/* Neural expected-expression check: residual = observed - expected log2(nTPM+1), both quantised as uint8 = 16*log2(nTPM+1);
   expected = denoising-autoencoder prediction from the rest of the line's transcriptome (255 = gene not modelled). Returns null if not modelled. */
function nnResidual(obsU8, expU8) { return expU8 === 255 ? null : (obsU8 - expU8) / 16; }
function claimScore(model, f) {
  var z = model.intercept;
  for (var i = 0; i < f.length; i++) z += model.coef[i] * (f[i] - model.mean[i]) / model.scale[i];
  return 1 / (1 + Math.exp(-z));
}
/* Expression-weighted candidates for a band at mass q: weight_j = Gaussian(m_j - q; sigma, 4 sigma cutoff) * nTPM_j (line-specific).
   Returns ECN of the weighted distribution, the count of expressed (>=1 nTPM) candidates within 4 sigma, and the top-k list. */
function weightedCandidates(idx, lineU8, q, sigma, exclude, k) {
  var sm = idx.sm, cut = 4 * sigma, a = lowerBound(sm, q - cut), b = upperBound(sm, q + cut), ws = [], sw = 0, nExpr = 0, i;
  for (i = a; i < b; i++) {
    var j = idx.order[i]; if (j === exclude) continue;
    var ntpm = Math.pow(2, lineU8[j] / 16) - 1; if (ntpm >= 1) nExpr++;
    var d = (sm[i] - q) / sigma, w = Math.exp(-0.5 * d * d) * ntpm;
    if (w > 0) { ws.push({ i: j, w: w, ntpm: ntpm, d: sm[i] - q }); sw += w; }
  }
  var H = 0; ws.forEach(function (x) { var p = x.w / sw; if (p > 0) H -= p * Math.log(p); });
  ws.sort(function (x, y) { return y.w - x.w; });
  return { ecn: sw > 0 ? Math.exp(H) : 0, nExpressed: nExpr, top: ws.slice(0, k).map(function (x) { return { i: x.i, share: x.w / sw, ntpm: x.ntpm, d: x.d }; }) };
}

/* ---------- Proportional mass tolerance ----------
   Gels resolve masses on a roughly logarithmic scale, so a fixed +/-1 kDa tolerance is too strict for large proteins and too loose for small ones.
   relEcnAt: ECN with Gaussian weights on ln(MW), sigma = s (fraction of the mass; 0.03 = 3%); lidx = buildIndex(ln masses).
   relWindowCount: proteins with |M - q| <= frac * q. */
function relEcnAt(lidx, q, s) { return q > 0 ? ecnAt(lidx.sm, Math.log(q), s) : 0; }
function relWindowCount(sm, q, frac) { return upperBound(sm, q * (1 + frac)) - lowerBound(sm, q * (1 - frac)); }
/* ---------- Ladder calibration ----------
   Least-squares fit of log10(kDa) = a + b * distance through the marker bands of an uncropped blot, then the apparent mass of a band with a
   95% prediction interval. pairs = [[kDa, distance], ...] (distance in any unit: mm, pixels, Rf). */
var T975 = [0, 12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086];
function ladderFit(pairs) {
  var P = pairs.filter(function (r) { return r[0] > 0 && isFinite(r[1]); }), n = P.length, i;
  if (n < 3) return null;
  var sx = 0, sy = 0; for (i = 0; i < n; i++) { sx += P[i][1]; sy += Math.log10(P[i][0]); }
  var xb = sx / n, yb = sy / n, sxx = 0, sxy = 0, syy = 0;
  for (i = 0; i < n; i++) { var dx = P[i][1] - xb, dy = Math.log10(P[i][0]) - yb; sxx += dx * dx; sxy += dx * dy; syy += dy * dy; }
  if (!(sxx > 0)) return null;
  var b = sxy / sxx, a = yb - b * xb, sse = 0;
  for (i = 0; i < n; i++) { var e = Math.log10(P[i][0]) - (a + b * P[i][1]); sse += e * e; }
  var dmin = Infinity, dmax = -Infinity; P.forEach(function (r) { dmin = Math.min(dmin, r[1]); dmax = Math.max(dmax, r[1]); });
  return { a: a, b: b, n: n, r2: syy > 0 ? 1 - sse / syy : 1, se: n > 2 ? Math.sqrt(sse / (n - 2)) : 0, xbar: xb, sxx: sxx, dmin: dmin, dmax: dmax };
}
function ladderPredict(fit, d) {
  var y = fit.a + fit.b * d, df = fit.n - 2, t = df < T975.length ? T975[df] : 1.96;
  var half = t * fit.se * Math.sqrt(1 + 1 / fit.n + (d - fit.xbar) * (d - fit.xbar) / fit.sxx);
  return { kda: Math.pow(10, y), lo: Math.pow(10, y - half), hi: Math.pow(10, y + half), extrapolated: d < fit.dmin || d > fit.dmax };
}

/* Point-to-point semi-log interpolation: log10(kDa) is interpolated linearly in distance between the two marker bands that bracket the band (outside
   the ladder, the two outermost markers on that side are extended). Real ladders are curved on a semi-log plot; on 14 openly licensed blots, held-out
   markers were predicted with a median error of 2.9% by this method against 10.7% by a single straight line through all markers. */
function ladderP2P(pairs, d) {
  var P = pairs.filter(function (r) { return r[0] > 0 && isFinite(r[1]); }).slice().sort(function (x, y) { return x[1] - y[1]; });
  var n = P.length, k;
  if (n < 2) return null;
  for (k = 1; k < n; k++) if (P[k][1] === P[k - 1][1]) return null;
  k = 1; while (k < n - 1 && P[k][1] < d) k++;
  var x0 = P[k - 1][1], x1 = P[k][1], y0 = Math.log10(P[k - 1][0]), y1 = Math.log10(P[k][0]);
  return { kda: Math.pow(10, y0 + (y1 - y0) * (d - x0) / (x1 - x0)), upper: P[k - 1][0], lower: P[k][0], extrapolated: d < P[0][1] || d > P[n - 1][1] };
}

/* antibody availability around a mass q - candidates within +-10%, how many have catalogued antibodies (Antibodypedia via UniProt),
   which common markers with antibodies are among them, and where the claimed protein ranks by antibody count. */
function antibodyAvailability(P, idx, i, q) {
  if (!P.abn) return null;
  var lo = lowerBound(idx.sm, q * 0.9), hi = upperBound(idx.sm, q * 1.1), n = 0, nab = 0, nwide = 0, mk = [], all = [], own = P.abn[i], above = 0;
  for (var k = lo; k < hi; k++) {
    var j = idx.order[k]; if (j === i) continue;
    var a = P.abn[j]; n++; if (a > 0) nab++; if (a >= 100) nwide++; if (a > own) above++;
    if (P.marker[j] && a > 0) mk.push([P.gene[j] || P.acc[j], a]);
    all.push([P.gene[j] || P.acc[j], a]);
  }
  mk.sort(function (x, y) { return y[1] - x[1]; }); all.sort(function (x, y) { return y[1] - x[1]; });
  return { n: n, nab: nab, nwide: nwide, markers: mk, top: all.slice(0, 5), own: own, rank: above + 1 };
}
/* PUMBA per cell line (median of the main peak) and reproducible additional bands, as stored strings 'HeLa:36.8;K562:37.3' and '13.3(2)' */
function pumbaLines(P, i) {
  if (!P.pcl || !P.pcl[i]) return null;
  var lines = P.pcl[i].split(';').map(function (x) { var p = x.split(':'); return [p[0], parseFloat(p[1])]; });
  var bands = P.pxb && P.pxb[i] ? P.pxb[i].split(';').map(function (x) { var m = x.match(/([0-9.]+)\((\d+)\)/); return m ? [parseFloat(m[1]), parseInt(m[2], 10)] : null; }).filter(Boolean) : [];
  return { lines: lines, bands: bands };
}
/* antibodies from other sources for proteins with no Antibodypedia entry, stored as 'r=12;v=Novus|Sigma-Aldrich;id=AB_1|AB_2;h=HPA031366|HPA0;c=1;a=1'
   (r = Antibody Registry records naming this protein, v = their vendors, id = example RRIDs, h = Human Protein Atlas antibodies, c = CPTC, a = ABCD) */
function otherAntibodies(P, i) {
  if (!P.abx || !P.abx[i]) return null;
  var o = { r: 0, v: [], id: [], h: [], c: false, a: false };
  P.abx[i].split(';').forEach(function (kv) { var k = kv.slice(0, kv.indexOf('=')), v = kv.slice(kv.indexOf('=') + 1);
    if (k === 'r') o.r = parseInt(v, 10) || 0; else if (k === 'v' || k === 'id' || k === 'h') o[k] = v ? v.split('|') : []; else if (k === 'c') o.c = v === '1'; else if (k === 'a') o.a = v === '1'; });
  return o;
}
function otherAbText(o) {
  var s = [];
  if (o.r) s.push('<b>' + o.r.toLocaleString() + '</b> record' + (o.r > 1 ? 's' : '') + ' in the Antibody Registry' + (o.v.length ? ' (' + o.v.map(esc).join(', ') + ')' : '') + (o.id.length ? '; e.g. ' + o.id.map(function (x) { return 'RRID:' + esc(x); }).join(', ') : ''));
  if (o.h.length) s.push('<b>' + o.h.length + '</b> Human Protein Atlas antibod' + (o.h.length > 1 ? 'ies' : 'y') + ' (' + o.h.slice(0, 4).map(esc).join(', ') + (o.h.length > 4 ? ', ...' : '') + '; sold as Atlas Antibodies)');
  if (o.c) s.push('a CPTC monoclonal antibody');
  if (o.a) s.push('a sequenced antibody in ABCD');
  return s.join('; ');
}
function wbValidated(P, i) {                                                     // western-blot-validated antibodies (HPA, YCharOS, ENCODE, PCRP)
  if (!P.abv) return null;
  var s = P.abv[i], o = { n: 0, h: 0, y: 0, e: 0, p: 0, x: [] };
  if (!s) return o;
  s.split(';').forEach(function (kv) { var k = kv.slice(0, kv.indexOf('=')), v = kv.slice(kv.indexOf('=') + 1); if (k === 'x') o.x = v ? v.split('|') : []; else o[k] = parseInt(v, 10) || 0; });
  return o;
}
function wbText(w) {
  var parts = [['h', 'HPA'], ['y', 'YCharOS knockout'], ['e', 'ENCODE'], ['p', 'PCRP']].filter(function (k) { return w[k[0]] > 0; }).map(function (k) { return k[1] + ' ' + w[k[0]]; });
  return w.n + ' distinct' + (parts.length ? ' (' + parts.join(', ') + ')' : '');
}
function knownFragments(P, i) {                                                  // known cleavage fragments (MEROPS M, TopFIND T, UniProt U; PROTOMAP flag)
  if (!P.kf || !P.kf[i]) return null;
  var parts = P.kf[i].split('|');
  return { protomap: parts[0] === 'P', f: parts[1] ? parts[1].split(';').map(function (x) { var y = x.split(':'); return { m: parseFloat(y[0]), s: y[1] }; }) : [] };
}
function sharedSeqs(P, i) {                                                      // parsed shared antigen (A) / epitope (E) partners
  if (!P.xr || !P.xr[i]) return [];
  return P.xr[i].split(';').map(function (x) { var p = x.split(':'); return { g: p[0], m: parseFloat(p[1]), s: p[2] }; });
}
function procanCall(PC, k, i) {                                                   // protein-level (ProCan) detection; k = HPA line index, i = atlas index
  if (!PC) return null;
  if (!PC.colOf) { PC.colOf = {}; PC.cols.forEach(function (a, c) { PC.colOf[a] = c; }); }
  var r = PC.hpa_to_row[String(k)], c = PC.colOf[i];
  if (r === undefined) return { state: 'noline' };
  if (c === undefined) return { state: 'noprot', line: PC.labels ? PC.labels[r] : PC.lines[r] };
  var byte = PC.B[r * PC.row_bytes + (c >> 3)];
  return { state: ((byte >> (c & 7)) & 1) ? 'detected' : 'low', line: PC.labels ? PC.labels[r] : PC.lines[r] };
}
/* number of proteins in each antibody-evidence tier (T0-T4) within [lo, hi), from the sorted index */
function binTierCounts(idx, abtier, lo, hi) {
  var c = [0, 0, 0, 0, 0], a = lowerBound(idx.sm, lo), b = lowerBound(idx.sm, hi);
  for (var k = a; k < b; k++) { var t = abtier[idx.order[k]]; if (t >= 0 && t <= 4) c[t]++; }
  return c;
}
function lineKey(name) { return String(name || '').toUpperCase().replace(/[^A-Z0-9]/g, ''); }
var CORE = { relEcnAt: relEcnAt, relWindowCount: relWindowCount, ladderFit: ladderFit, ladderPredict: ladderPredict, ladderP2P: ladderP2P, lowerBound: lowerBound, upperBound: upperBound, buildIndex: buildIndex, ecnAt: ecnAt,
  windowCount: windowCount, ecnLandscape: ecnLandscape, findBin: findBin, auditScore: auditScore, scoreTerms: scoreTerms,
  nearest: nearest, searchProteins: searchProteins, pctFromQuant: pctFromQuant, claimFeatures: claimFeatures, nnResidual: nnResidual,
  claimScore: claimScore, weightedCandidates: weightedCandidates, antibodyAvailability: antibodyAvailability, pumbaLines: pumbaLines, lineKey: lineKey, otherAntibodies: otherAntibodies, sharedSeqs: sharedSeqs, procanCall: procanCall, wbValidated: wbValidated, knownFragments: knownFragments, binTierCounts: binTierCounts };
if (typeof module !== 'undefined' && module.exports) { module.exports = CORE; return; }
if (typeof document === 'undefined') return;

/* ---------------- UI ---------------- */
var $ = function (id) { return document.getElementById(id); };
var state = { datasets: [], data: null, idx: null, cache: {}, bins: [], sort: { key: 'lo', dir: 1 }, lookupHits: [], queryRows: [], lastQuery: null };

function esc(s) { return String(s == null ? '' : s).replace(/[&<>"']/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]; }); }
function f2(x) { return Number(x).toFixed(2); }
function f1(x) { return Number(x).toFixed(1); }
function fd(x) { if (x && typeof x === 'object') x = x.d; x = Math.abs(x) < 0.005 ? 0 : Number(x); return (x > 0 ? '+' : '') + x.toFixed(2); }
var PRIO_TXT = { high: 'High', elevated: 'Elevated', routine: 'Routine' };
function badge(p) { return '<span class="badge ' + esc(p) + '">' + esc(PRIO_TXT[p] || p) + '</span>'; }
function famText(b) {                                                           // largest UniProt protein families of a neighbourhood (the biological reason for its crowding)
  return b && b.fam && b.fam.length ? b.fam.map(function (f) { return esc(f[0]) + ' (' + f[1] + ')'; }).join(', ') : '';
}
function termText(b) {                                                          // points per score term and the leading term of a neighbourhood
  var st = scoreTerms(state && state.data && state.data.weights, b);
  return 'score points: density ' + f1(st.terms[0][1]) + ', markers ' + f1(st.terms[1][1]) + ', signalling ' + f1(st.terms[2][1]) + ', families ' + f1(st.terms[3][1]) + '; <b>largest term: ' + st.top + '</b>';
}
function binLabel(b) { return b ? b.lo + '-' + b.hi + ' kDa' : 'n/a'; }
/* the default human dataset uses apparent (gel) masses in p.mw; p.mwth holds the theoretical mass, p.msrc 1 = measured, 2 = predicted */
function thm(P, i) { return P.mwth ? P.mwth[i] : P.mw[i]; }
function isApp(D) { return !!(D && D.mass_basis === 'apparent'); }
function mlab(D) { return isApp(D) ? 'Gel mass (kDa)' : 'MW (kDa)'; }
function interpText(D) { return isApp(D) ? 'High audit priority means that many alternative proteins and common controls run at about this apparent (gel) mass; it is not evidence that a band is mis-identified or manipulated. Apparent masses are measured (PUMBA) or predicted, and the gel scale depends on the gel system and ladder, so positions are approximate; the effective candidate number measures mass compatibility, not the number of antibody-reactive proteins.' : INTERP; }
function tags(P, i) {
  var s = '';
  if (P.marker[i]) s += '<span class="tag">marker</span>';
  if (P.sig[i]) s += '<span class="tag">signalling</span>';
  if (P.fam[i]) P.fam[i].split(';').forEach(function (f) { f = f.trim(); if (f) s += '<span class="tag">' + esc(f) + '</span>'; });
  return s;
}
function csvCell(v) { v = String(v == null ? '' : v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; }
function download(name, rows) {
  var text = rows.map(function (r) { return r.map(csvCell).join(','); }).join('\n') + '\n';
  var a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([text], { type: 'text/csv' }));
  a.download = name; document.body.appendChild(a); a.click();
  setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 500);
}
function fetchJSON(url) {
  return fetch(url).then(function (r) { if (!r.ok) throw new Error(url + ' -> HTTP ' + r.status); return r.json(); });
}
function showLoadError(e) {
  $('fileWarnMsg').textContent = 'Error: ' + (e && e.message ? e.message : e) + (location.protocol === 'file:' ? ' (page opened from file://).' : '');
  $('fileWarn').hidden = false;
}

/* ----- tabs ----- */
var TABS = ['lookup', 'query', 'sample', 'bins', 'about'];
function selectTab(name, focus) {
  TABS.forEach(function (t) {
    var on = t === name, tb = $('tab-' + t);
    tb.setAttribute('aria-selected', on); tb.tabIndex = on ? 0 : -1;
    $('panel-' + t).hidden = !on;
    if (on && focus) tb.focus();
  });
  if (name === 'query' && state.lastQuery) drawChart();
}
function initTabs() {
  TABS.forEach(function (t, i) {
    $('tab-' + t).addEventListener('click', function () { selectTab(t); });
    $('tab-' + t).addEventListener('keydown', function (e) {
      var L = TABS.length, j = e.key === 'ArrowRight' ? (i + 1) % L : e.key === 'ArrowLeft' ? (i + L - 1) % L : e.key === 'Home' ? 0 : e.key === 'End' ? L - 1 : -1;
      if (j >= 0) { e.preventDefault(); selectTab(TABS[j], true); }
    });
  });
}

/* ----- dataset loading ----- */
function loadDataset(key) {
  var d = state.datasets.filter(function (x) { return x.key === key; })[0];
  $('dsinfo').textContent = 'Loading ' + d.species + '...';
  return fetchJSON(d.file).then(function (data) {
    if (data.key === 'human' || data.key === 'human_apparent') {          // HPA tissue RNA consensus, loaded once for the evidence profile
      if (!window.TISSUES) fetchJSON('data/tissues.json').then(function (t) { var b = atob(t.data), u = new Uint8Array(b.length); for (var z = 0; z < b.length; z++) u[z] = b.charCodeAt(z); t.X = u; window.TISSUES = t; }).catch(function () {});
    }
    state.data = data; state.idx = buildIndex(data.p.mw); state.lidx = buildIndex(data.p.mw.map(Math.log)); state.cache = {}; state.claimI = null;
    state.bins = data.bins.slice().sort(function (a, b) { return a.lo - b.lo; });
    if (data.p.abtier) state.bins.forEach(function (b) { var c = binTierCounts(state.idx, data.p.abtier, b.lo, b.hi); for (var t = 0; t < 5; t++) b['T' + t] = c[t]; });
    $('dsinfo').textContent = data.species + ' - ' + data.n.toLocaleString() + ' proteins' + (data.description ? ' (' + data.description + ')' : '');
    $('lookupDetail').hidden = true; $('lookupTable').hidden = true; $('lookupCsv').hidden = true; $('lookupStatus').textContent = '';
    $('qOut').hidden = true; state.lastQuery = null; $('qClaimHits').innerHTML = '';
    var mx = 0; state.bins.forEach(function (b) { if (b.hi > mx) mx = b.hi; });
    $('fLo').placeholder = '0'; $('fHi').placeholder = String(mx);
    renderBins();
  }).catch(showLoadError);
}

/* ----- tab 1: lookup ----- */
function hitRow(i, extra) {
  var P = state.data.p, mw = P.mw[i], b = findBin(state.bins, mw);
  return '<tr class="hit" tabindex="0" data-i="' + i + '"><td>' + esc(P.gene[i]) + '</td><td>' + esc(P.acc[i]) + '</td><td>' + esc(P.name[i]) +
    '</td><td>' + f2(mw) + '</td><td>' + esc(binLabel(b)) + '</td><td>' + (b ? badge(b.prio) : '') + '</td><td>' + f1(P.ecn[i]) + '</td><td>' + tags(P, i) + '</td></tr>';
}
function runLookup() {
  var P = state.data.p, hits = searchProteins(P, $('lookupQ').value, 50), t = $('lookupTable');
  state.lookupHits = hits;
  $('lookupDetail').hidden = true;
  if (!$('lookupQ').value.trim()) { $('lookupStatus').textContent = 'Type a gene symbol, accession or name.'; t.hidden = true; $('lookupCsv').hidden = true; return; }
  $('lookupStatus').textContent = hits.length ? hits.length + ' hit(s) shown (max 50). Select a row for details.' : 'No matches in this dataset.';
  t.hidden = !hits.length; $('lookupCsv').hidden = !hits.length;
  t.innerHTML = '<thead><tr><th>Gene</th><th>Accession</th><th>Name</th><th>' + mlab(state.data) + '</th><th>Neighbourhood</th><th>Priority</th><th>ECN (sigma 1)</th><th>Tags</th></tr></thead><tbody>' + hits.map(hitRow).join('') + '</tbody>';
}
/* Evidence profile: the claim is described along separate dimensions instead of one score.
   claimKda = band mass claimed or seen (optional); sample = HTML summary of the Sample check (optional). */
function evidenceProfile(D, P, idx, lidx, bins, i, claimKda, sample, lineName) {
  var mw = P.mw[i], th = thm(P, i), b = findBin(bins, mw), q = claimKda > 0 ? claimKda : mw, n = P.mw.length;
  var selfIn = (mw >= q * 0.9 && mw <= q * 1.1) ? 1 : 0, w10 = relWindowCount(idx.sm, q, 0.10) - selfIn, recn = relEcnAt(lidx, q, 0.03);   // subtract the protein only if it lies in the window
  var rows = [], ask = [];
  rows.push(['Mass crowding', (b ? badge(b.prio) + ' neighbourhood ' + esc(binLabel(b)) + ' (' + termText(b) + (famText(b) ? '; largest protein families: ' + famText(b) : '') + '); ' : '') + 'ECN (sigma 1 kDa) ' + f1(ecnAt(idx.sm, q, 1)) +
    '; <b>' + w10.toLocaleString() + '</b> other proteins within &plusmn;10% of ' + f1(q) + ' kDa; proportional ECN (sigma 3%) ' + f1(recn) + ' (' + (100 * recn / n).toFixed(1) + '% of the proteome).' +
    ' <span class="muted">Most proteins sit in crowded regions, so this alone does not single out a claim.</span>']);
  var obs = P.obs && P.obs[i] > 0 ? P.obs[i] : 0, pa = P.pa && P.pa[i] > 0 ? P.pa[i] : 0, ref = obs || pa, mig;
  var pl = pumbaLines(P, i), lineObs = 0;
  if (obs) {
    mig = '<b>Measured</b> (PUMBA): ' + f1(obs) + ' kDa (' + (obs >= th ? '+' : '') + Math.round(100 * (obs / th - 1)) + '% vs theoretical ' + f2(th) + ' kDa).';
    if (pl) {
      mig += ' By cell line: ' + pl.lines.map(function (x) { var hit = lineName && lineKey(x[0]) === lineKey(lineName); if (hit) lineObs = x[1]; return (hit ? '<b>' : '') + esc(x[0]) + ' ' + f1(x[1]) + (hit ? '</b>' : ''); }).join(', ') + ' kDa.';
      if (pl.bands.length) mig += ' <b>Additional reproducible band' + (pl.bands.length > 1 ? 's' : '') + ':</b> ' + pl.bands.map(function (b) { return f1(b[0]) + ' kDa (' + b[1] + ' runs)'; }).join(', ') + ' - a band there can be a form of this protein (cleavage, processing, modification or isoform).';
    }
  }
  else if (pa) mig = 'Not measured. <b>Predicted</b> about ' + f1(pa) + ' kDa (' + (D && D.pa_how ? 'range ' : '80% range ') + f1(P.palo[i]) + '-' + f1(P.pahi[i]) + ' kDa) ' + (D && D.pa_how ? esc(D.pa_how) : 'by a sequence-based model') + '; a prediction, not a measurement.';
  else mig = 'No migration data; theoretical mass ' + f2(th) + ' kDa only.';
  if (claimKda > 0) {
    // each reference is tested separately (within 10% of the theoretical mass, of the measured/predicted apparent mass, or inside the 80% prediction range)
    var near = function (x) { return x > 0 && Math.abs(claimKda / x - 1) <= 0.10; };
    var ok = near(th) || near(ref) || (!obs && pa > 0 && P.palo && P.pahi && claimKda >= 0.9 * P.palo[i] && claimKda <= 1.1 * P.pahi[i]), okBand = pl && pl.bands.some(function (b) { return Math.abs(claimKda / b[0] - 1) <= 0.10; });
    var viaBand = !ok && okBand;
    if (viaBand) { ok = true; mig += ' Band entered: ' + f1(claimKda) + ' kDa - matches an <b>additional PUMBA band</b> of this protein (&plusmn;10%).'; }
    if (!viaBand) mig += ' Band entered: ' + f1(claimKda) + ' kDa - ' + (ok ? 'consistent with the theoretical' + (ref ? ' or reference apparent' : '') + ' mass (&plusmn;10%' + (!obs && pa ? '; for a predicted mass, its 80% range' : '') + ').' : '<b>outside &plusmn;10%</b> of the theoretical' + (ref ? ' and reference apparent' : '') + ' mass.');
    if (!ok) { mig += ' <span class="muted">Many proteins legitimately run far from their theoretical mass (glycosylation, processing, membrane proteins); a documented apparent mass for this protein (literature or a knockout-validated blot) settles this.</span>';
      ask.push('an explanation of the band position (modification, processing, isoform, gel percentage) or evidence that the band is the claimed protein'); }
  } else if (ref && Math.abs(ref / th - 1) > 0.10) ask.push('the band mass actually observed, because this protein typically runs ' + Math.round(100 * Math.abs(ref / th - 1)) + '% ' + (ref > th ? 'heavier' : 'lighter') + ' than its theoretical mass');
  rows.push(['Where it runs on SDS-PAGE', mig]);
  var kfr = knownFragments(P, i);
  if (kfr) {                                                                    // known fragments that can give a genuine lower band
    var srcName = function (s) { return s.split('').map(function (c) { return { M: 'MEROPS', T: 'TopFIND', U: 'UniProt' }[c]; }).join(', '); };
    var hit = claimKda ? kfr.f.filter(function (x) { return Math.abs(x.m / claimKda - 1) <= 0.10; }) : [];
    rows.push(['Known fragments (possible lower bands)', (kfr.f.length ? kfr.f.map(function (x) { var b = hit.indexOf(x) >= 0; return (b ? '<b>' : '') + f1(x.m) + ' kDa' + (b ? '</b>' : '') + ' <span class="muted">(' + srcName(x.s) + ')</span>'; }).join(', ') + '.' : 'No catalogued fragment of at least 10 kDa.') +
      (kfr.protomap ? ' <b>Cleaved during apoptosis</b> in PROTOMAP (Jurkat cells).' : '') +
      (hit.length ? ' <b>The band entered (' + f1(claimKda) + ' kDa) matches a known fragment of this protein (&plusmn;10%)</b>: it may be a genuine cleavage product rather than another protein; ask whether the antibody epitope lies in that fragment.' : '') +
      ' <span class="muted">Fragments of at least 10 kDa and at least 10% lighter than the full-length protein, from physiological cleavages (MEROPS), cleavages and protein termini (TopFIND) and processed chains (UniProt); reproducible lower PUMBA bands matched such fragments more often than chance (49 of 88 against 36). Most cleavages are not catalogued.</span>']);
  }
  if (P.pe && P.pe[i]) {                                                       // UniProt protein existence ('missing proteins', PE2-PE4)
    var pe = P.pe[i], pet = ['', 'evidence at protein level', 'evidence at transcript level only', 'inferred from homology', 'predicted', 'uncertain'][pe] || '';
    rows.push(['Protein existence', 'UniProt PE' + pe + ' (' + pet + ').' + (pe >= 2 && pe <= 4 ? ' <b>A "missing protein"</b>: never confirmed at the protein level (Human Proteome Project). A western blot claiming it carries the whole identification, so the antibody\'s specificity needs direct evidence.' : pe === 5 ? ' The existence of this protein is uncertain.' : '')]);
    if (pe >= 2) ask.push('direct evidence that the antibody detects this protein (knockout/knockdown or overexpression control, or mass-spectrometric confirmation), because UniProt has no protein-level evidence for it');
  }
  if (P.xr && P.xr[i]) {                                                       // shared antigen (A, HPA) or epitope (E, IEDB) sequence
    var xs = sharedSeqs(P, i);
    var near = xs.filter(function (x) { return Math.abs(x.m / q - 1) <= 0.10; });
    rows.push(['Shared antigen or epitope sequence', xs.map(function (x) { var nb = Math.abs(x.m / q - 1) <= 0.10; return (nb ? '<b>' : '') + esc(x.g) + ' (' + f1(x.m) + ' kDa; ' + (x.s.indexOf('A') >= 0 ? 'HPA antigen' : '') + (x.s.length > 1 ? ', ' : '') + (x.s.indexOf('E') >= 0 ? 'IEDB epitope' : '') + ')' + (nb ? '</b>' : ''); }).join(', ') + '.' +
      (near.length ? ' Proteins in bold run within &plusmn;10% of ' + f1(q) + ' kDa, so an antibody recognising the shared sequence could give a band of the same size.' : '') +
      ' <span class="muted">Identical eight-residue stretches of Human Protein Atlas antigens or IEDB-mapped epitopes; potential, not demonstrated, cross-reactivity. Commercial antibodies with unknown immunogens are not covered.</span>']);
  }
  else if (P.xr) rows.push(['Shared antigen or epitope sequence', 'None found: no other human protein contains an identical eight-residue stretch of a Human Protein Atlas antigen of this protein or of an IEDB-mapped epitope. <span class="muted">This covers only antibodies with a known immunogen (HPA) and mapped epitopes; commercial antibodies with undisclosed immunogens are not covered.</span>']);
  var TS = (typeof window !== 'undefined') ? window.TISSUES : null;          // tissue expression (HPA RNA consensus)
  if (TS && TS.X && P.gene.length === TS.n_proteins) {
    var nt = TS.tissues.length, vals = [];
    for (var tt = 0; tt < nt; tt++) vals.push([TS.tissues[tt], Math.pow(2, TS.X[i * nt + tt] / 16) - 1]);
    var det = vals.filter(function (x) { return x[1] >= 1; }).length; vals.sort(function (a, b) { return b[1] - a[1]; });
    rows.push(['Tissue expression (RNA)', det ? 'Detected (&ge;1 nTPM) in ' + det + ' of ' + nt + ' tissues; highest in ' + vals.slice(0, 3).map(function (x) { return esc(x[0]) + ' (' + f1(x[1]) + ')'; }).join(', ') + ' nTPM.' +
      (det <= 5 ? ' <b>Restricted expression:</b> a claim in another tissue needs evidence that the protein is present there.' : '') + ' <span class="muted">Human Protein Atlas tissue consensus; RNA is not protein.</span>'
      : 'No HPA tissue RNA data, or not detected in any tissue.']);
  }
  if (P.abtier) rows.push(['Antibody-evidence tier', ['T0: no antibody in Antibodypedia or the Antibody Registry and none tested for western blot (HPA, YCharOS)', 'T1: antibodies catalogued, none tested for western blot in HPA or YCharOS', 'T2: tested for western blot without support', 'T3: an antibody supported for western blot at the predicted size (HPA)', 'T4: independently validated for western blot (HPA enhanced validation or YCharOS knockout)'][P.abtier[i]] +
    (P.abtier[i] === 0 && otherAntibodies(P, i) ? ' Other sources do list antibodies (see Antibody availability).' : '') + ' <span class="muted">Applies to the protein, not to the antibody actually used.</span>' +
    '<br><b>Why it matters:</b> a western blot identifies a protein only through its antibody. A band at the expected mass shows that the antibody bound a protein of that size, not that it bound the claimed one: in knockout tests of 602 antibodies, 13% gave a band of the expected size that came from another protein (4% of recombinant, 20% of polyclonal antibodies). A band detected with an independently validated antibody (T4) is stronger evidence than one detected with an antibody never tested for western blotting (T0-T2), for which a knockout, knockdown or orthogonal control is the most direct evidence of identity.']);
  if (P.pt && P.pt[i]) {
    var pp = P.pt[i].split('|'), lab = { N: 'N-glycosylation', O: 'O-glycosylation', L: 'lipidation', U: 'ubiquitin/SUMO', P: 'phosphorylation' };
    var mods = pp[0] ? pp[0].split(',').map(function (x) { return lab[x[0]] + ' ' + x.slice(1); }).join(', ') : 'none of the classes counted';
    var isos = pp[1] ? pp[1].split(';').map(function (x) { var y = x.split(':'); return esc(y[0]) + ' (' + f1(parseFloat(y[1])) + ' kDa)'; }).join(', ') : 'none detected';
    rows.push(['Modifications and isoforms (detected only)', 'Experimental modification sites: ' + mods + '. Isoforms detected by mass spectrometry: ' + isos + '.' +
      ' <span class="muted">Only sites with experimental evidence (UniProt) and isoforms with distinguishing peptides (PeptideAtlas); annotated-only forms are not shown. N-glycosylation and ubiquitination tend to make a band run heavier.</span>']);
  }
  var av = antibodyAvailability(P, idx, i, q), ox = otherAntibodies(P, i);
  if (av) {                                                                     // shown as a list, with other sources when Antibodypedia lists none
    var g0 = esc(P.gene[i] || P.acc[i]), li = [];
    li.push(av.own > 0 ? '<b>This protein:</b> ' + g0 + ' has <b>' + av.own.toLocaleString() + '</b> catalogued antibodies (Antibodypedia); rank <b>' + av.rank + '</b> of ' + (av.n + 1).toLocaleString() + ' proteins within &plusmn;10% of ' + f1(q) + ' kDa (1 = most antibodies).'
      : '<b>This protein:</b> no Antibodypedia entry for ' + g0 + '. ' + (ox ? 'Other sources list: ' + otherAbText(ox) + '. Because Antibodypedia lists none, the antibody actually used should be identified (supplier, catalogue number, RRID).' : '<b>No antibody found</b> in Antibodypedia, the Antibody Registry, the Human Protein Atlas, CPTC or ABCD: the antibody used must be identified (custom, in-house or another source) and its validation shown.'));
    var wv = wbValidated(P, i);
    if (wv) li.push('<b>Western-blot-validated antibodies:</b> ' + (wv.n ? wbText(wv) + '; e.g. ' + wv.x.map(esc).join(', ') + (wv.n > wv.x.length ? ', ...' : '') + '.'
      : 'none found in HPA, YCharOS, ENCODE or PCRP; ' + (av.own > 0 ? 'the catalogued antibodies have no independent western-blot validation in these resources, so ask how the antibody used was validated.' : 'ask how the antibody used was validated.')));
    li.push('<b>Neighbours with antibodies:</b> ' + av.nab.toLocaleString() + ' of the ' + av.n.toLocaleString() + ' other proteins within &plusmn;10% have at least one antibody; ' + av.nwide.toLocaleString() + ' have 100 or more.');
    li.push('<b>Loading/compartment markers with antibodies nearby:</b> ' + (av.markers.length ? av.markers.slice(0, 6).map(function (x) { return esc(x[0]) + ' (' + x[1].toLocaleString() + ')'; }).join(', ') : 'none in this window') + '.');
    li.push('<b>Most antibody-rich neighbours:</b> ' + av.top.map(function (x) { return esc(x[0]) + ' (' + x[1].toLocaleString() + ')'; }).join(', ') + '.');
    var t = '<ul class="ask">' + li.map(function (x) { return '<li>' + x + '</li>'; }).join('') + '</ul>' +
      '<p><b>How to use this:</b> compare the antibody named in the paper (RRID, supplier and catalogue number) with the validated antibodies listed above; if it is not among them, ask how it was validated. The antibody-rich neighbours and loading controls are the proteins whose antibodies and blots are most readily at hand in a laboratory, and therefore the most likely sources of a reused or mislabelled band of this size.</p>' +
      '<span class="muted">Context, not a prediction: in documented relabelling cases both proteins were usually well studied (the source had a median of 2,248 catalogued antibodies, against about 161 for random proteins of the same mass), but most sources were not within &plusmn;10% of the claimed mass. Counts cover all applications (Antibodypedia via UniProt); other sources are searched only for proteins without an Antibodypedia entry.</span>';
    rows.push(['Antibody availability', t]);
    if (!av.own) ask.push(ox ? 'the identity (supplier, catalogue number, RRID) and validation of the antibody used, because no antibody for this protein is listed in Antibodypedia (other sources list some)'
      : 'the identity, source and validation of the antibody used, because no antibody for this protein was found in Antibodypedia, the Antibody Registry, the Human Protein Atlas, CPTC or ABCD');
  }
  if (P.abt) {
    var a = 'Human Protein Atlas: ' + (P.abt[i] ? P.abs[i] + ' of ' + P.abt[i] + ' antibodies verified for WB (band at the predicted size)' : 'no WB-tested antibody') + '. ';
    var yt = P.ogs[i] + P.ogl[i] + P.ogn[i];
    a += yt ? 'YCharOS knockout test: ' + yt + ' antibodies (' + P.ogs[i] + ' supportive, ' + P.ogl[i] + ' limited, ' + P.ogn[i] + ' not supportive) - check that the antibody used is a supportive one.' : 'No YCharOS knockout characterisation.';
    a += ' <span class="muted">Vendor datasheet images are not counted as evidence.</span>';
    rows.push(['Independent antibody evidence', a]);
    if (!P.abs[i] && !P.ogs[i]) ask.push('specificity evidence for the antibody (knockout/knockdown lane or an orthogonal method), because no independent public validation was found');
  } else rows.push(['Independent antibody evidence', '<span class="muted">Available for human proteins only.</span>']);
  rows.push(['Sample context', sample || ((D.key === 'human' || D.key === 'human_apparent') ? 'Not checked here - use the <b>Sample check</b> tab to test the cell line used.' : '<span class="muted">Cell-line check available for human only.</span>')]);
  var glance = [];                                                               // one line per layer: which layers call for evidence for this protein or claim
  if (b) glance.push('<b>Mass</b>: ' + badge(b.prio) + ' (' + esc(scoreTerms(state && state.data && state.data.weights, b).top) + ')');
  if (claimKda > 0) glance.push('<b>Band position</b>: ' + (ok ? 'consistent' : '<b>outside &plusmn;10%</b>'));
  if (P.abtier) glance.push('<b>Antibody</b>: T' + P.abtier[i] + (P.abtier[i] >= 3 ? ' (supported for western blotting)' : ' (<b>no antibody supported for western blotting</b>)'));
  if (P.pe && P.pe[i]) glance.push('<b>Protein existence</b>: PE' + P.pe[i] + (P.pe[i] >= 2 && P.pe[i] <= 4 ? ' (<b>missing protein</b>)' : ''));
  glance.push('<b>Sample</b>: ' + (sample ? (/flagged \(/.test(sample) ? '<b>flagged: ' + esc((/flagged \(([^)]*)\)/.exec(sample) || [0, 'expression check'])[1]) + '</b>' : /not flagged/.test(sample) ? 'not flagged' : 'see below') : 'not checked (Sample check tab)'));
  var stInc = (claimKda > 0 && ok === false) || (sample && /flagged \(/.test(sample)),           // overall evidence status: a decision table, not a score
      stUnv = (P.abtier && P.abtier[i] <= 2) || (P.pe && P.pe[i] >= 2 && P.pe[i] <= 4),
      stTxt = stInc ? '<b>Overall: contradicted</b> (the band position or the sample contradicts the claim)' : stUnv ? '<b>Overall: unverified</b> (no antibody supported for western blotting, or no protein-level evidence)' : 'Overall: consistent (no layer calls for specific evidence)';
  glance.unshift(stTxt + (sample ? '' : ' <span class="muted">- sample not yet checked</span>'));
  rows.unshift(['Layers at a glance', glance.join(' &middot; ') + ' <span class="muted">The layers answer different questions, so they do not contradict each other: <b>mass</b> - how many proteins could give a band of this size; <b>antibody</b> - whether an antibody has been shown to tell this protein from them; <b>sample</b> - whether the protein can be present in the cell line. Ask for further evidence whenever any layer is in bold; a crowded neighbourhood together with no supported antibody (T0-T2) is where a specificity control matters most.</span>']);
  var base = ['the full, uncropped blot with the molecular-weight ladder', 'the band mass labelled on the figure', 'antibody supplier, catalogue or clone number and RRID', 'a specificity control (knockout/knockdown or orthogonal method) and positive/negative control lysates', 'the number of independent replicates'];
  rows.push(['What to ask for', '<ul class="ask">' + ask.map(function (x) { return '<li><b>' + esc(x) + '</b></li>'; }).join('') + base.map(function (x) { return '<li>' + esc(x) + '</li>'; }).join('') + '</ul>']);
  return '<h3>Evidence profile</h3><div class="tablewrap"><table class="profile"><tbody>' + rows.map(function (r) { return '<tr' + (r[0] === 'Antibody availability' ? ' id="abrow"' : r[0] === 'Shared antigen or epitope sequence' ? ' id="xrrow"' : '') + '><th scope="row">' + r[0] + '</th><td>' + r[1] + '</td></tr>'; }).join('') + '</tbody></table></div>' +
    '<p class="muted">Each line is a separate kind of evidence; they are not combined into one score. None of them is evidence of misconduct.</p>';
}
function abSummary(P, i) {                                                       // antibody summary at the top of the protein view
  var av = antibodyAvailability(P, state.idx, i, P.mw[i]); if (!av) return '';
  var ox = otherAntibodies(P, i), tier = P.abtier ? ' &middot; evidence tier <b>T' + P.abtier[i] + '</b>' : '';
  var abr = P.abr ? ' &middot; <b>' + P.abr[i].toLocaleString() + '</b> in the Antibody Registry' : '';     // full Registry export, every protein
  var own = av.own > 0 ? '<b>' + av.own.toLocaleString() + '</b> catalogued (Antibodypedia), rank <b>' + av.rank + '</b> of ' + (av.n + 1).toLocaleString() + ' proteins within &plusmn;10%' + abr
    : 'none in Antibodypedia' + (ox ? '; other sources: ' + otherAbText(ox) : '; none found in the Antibody Registry, HPA, CPTC or ABCD either');
  var wv = wbValidated(P, i), wvt = wv ? ' &middot; <b>' + (wv.n ? wv.n.toLocaleString() : 'none') + '</b> western-blot-validated' : '';
  if (av.own <= 0 && P.abr && P.abr[i] > 0 && !ox) own = 'none in Antibodypedia' + abr;
  return '<p class="abline"><b>Antibodies:</b> ' + own + wvt + tier + ' &middot; ' + av.nab.toLocaleString() + ' of ' + av.n.toLocaleString() + ' neighbours have antibodies' +
    (av.markers.length ? ' &middot; markers nearby: ' + av.markers.slice(0, 4).map(function (x) { return esc(x[0]); }).join(', ') : '') + ' <a href="#abrow">details below</a></p>';
}
function xrSummary(P, i, q) {                                                    // shared-sequence (cross-reactivity) summary at the top
  if (!P.xr) return '';
  var xs = sharedSeqs(P, i);
  if (!xs.length) return '<p class="abline"><b>Shared antigen/epitope sequences (possible cross-reactivity):</b> none found in other human proteins <a href="#xrrow">details below</a></p>';
  var near = xs.filter(function (x) { return Math.abs(x.m / q - 1) <= 0.10; });
  return '<p class="abline"><b>Shared antigen/epitope sequences (possible cross-reactivity):</b> ' + xs.length + ' protein' + (xs.length > 1 ? 's' : '') +
    (near.length ? ', <b>' + near.length + ' of similar size (&plusmn;10%)</b>: ' + near.slice(0, 5).map(function (x) { return esc(x.g); }).join(', ') : ', none of similar size') + ' <a href="#xrrow">details below</a></p>';
}
function openDetail(i) {
  var P = state.data.p, mw = P.mw[i], b = findBin(state.bins, mw), delta = 2;
  var win = windowCount(state.idx.sm, mw, delta) - 1;
  var near = nearest(state.idx, mw, 16).filter(function (x) { return x.i !== i; }).slice(0, 15);
  var h = '<h2>' + esc(P.gene[i] || P.acc[i]) + ' <small>' + esc(P.acc[i]) + '</small></h2><p>' + esc(P.name[i]) + '</p><p>' +
    (P.mwth ? '<b>Gel (apparent) mass:</b> ' + f1(mw) + ' kDa (' + (P.msrc && P.msrc[i] === 1 ? 'measured, PUMBA' : 'predicted') + ') &middot; <b>Theoretical:</b> ' + f2(P.mwth[i]) + ' kDa' : '<b>MW:</b> ' + f2(mw) + ' kDa') + ' &middot; <b>Neighbourhood:</b> ' + esc(binLabel(b)) + ' ' + (b ? badge(b.prio) : '') +
    ' &middot; <b>ECN (sigma 1 kDa):</b> ' + f1(P.ecn[i]) + '</p>' +
    (P.obs ? '<p><b>Observed SDS-PAGE mass:</b> ' + (P.obs[i] > 0 ? f1(P.obs[i]) + ' kDa (' + (P.obs[i] / thm(P, i) >= 1 ? '+' : '') + Math.round(100 * (P.obs[i] / thm(P, i) - 1)) + '% vs theoretical' + (P.mwth ? ')' : '; run a band query at this mass too)') : 'not measured') +
      ' <span class="muted">[' + esc(state.data.obs_note || '') + ']</span></p>' : '') +
    (state.data.mass_note ? '<p class="muted">' + esc(state.data.mass_note) + '</p>' : '') + '<p>' + tags(P, i) + (state.data.fam_note ? ' <span class="muted">(' + esc(state.data.fam_note) + ')</span>' : '') + '</p>' +
    '<p><b>Other proteins within &plusmn;' + delta + ' kDa:</b> ' + win + '</p>' + abSummary(P, i) + xrSummary(P, i, mw) + evidenceProfile(state.data, P, state.idx, state.lidx, state.bins, i, 0, '');
  if (b) h += '<p><b>Neighbourhood totals:</b> N=' + b.N + ', M=' + b.M + ', S=' + b.S + ', F=' + b.F + ', audit-burden score=' + f2(b.score) + ' (' + termText(b) + ').' + (famText(b) ? '<br><b>Largest protein families here:</b> ' + famText(b) + ' <span class="muted">- members of one family share a domain architecture and hence a similar mass, which is why they crowd the same neighbourhood.</span>' : '') +
    '<br><b>Marker genes here:</b> ' + (b.markers && b.markers.length ? esc(b.markers.join(', ')) : 'none') + '</p>';
  var stem = (P.gene[i] || '').replace(/[0-9]+[A-Z]?[0-9]*$/, '');
  if (stem.length >= 3) {
    var rel = []; for (var j = 0; j < P.gene.length; j++) if (j !== i && P.gene[j] && P.gene[j].indexOf(stem) === 0 && /^[0-9]/.test(P.gene[j].slice(stem.length)) && Math.abs(P.mw[j] - mw) <= 0.2 * mw) rel.push(j);
    rel.sort(function (x, y) { return Math.abs(P.mw[x] - mw) - Math.abs(P.mw[y] - mw); });
    h += '<p><b>Same-family proteins (gene-symbol stem "' + esc(stem) + '") within &plusmn;20% of this mass:</b> ' + (rel.length ? rel.slice(0, 12).map(function (j) { return esc(P.gene[j]) + ' (' + f2(P.mw[j]) + ')'; }).join(', ') : 'none') +
      ' <span class="muted">- paralogues are the most likely cross-reacting proteins for an antibody.</span></p>';
  }
  h += '<h3>15 nearest proteins by ' + (isApp(state.data) ? 'gel mass' : 'MW') + '</h3><div class="tablewrap"><table><thead><tr><th>Gene</th><th>' + mlab(state.data) + '</th><th>Delta (kDa)</th><th>Tags</th></tr></thead><tbody>' +
    near.map(function (x) { return '<tr><td>' + esc(P.gene[x.i] || P.acc[x.i]) + '</td><td>' + f2(P.mw[x.i]) + '</td><td>' + fd(x) + '</td><td>' + tags(P, x.i) + '</td></tr>'; }).join('') + '</tbody></table></div>' +
    '<p class="muted">Priority describes the neighbourhood, not this protein or any experiment.</p>';
  var c = $('lookupDetail'); c.innerHTML = h; c.hidden = false; c.focus(); c.scrollIntoView({ block: 'nearest' });
}
function lookupCsv() {
  var P = state.data.p, rows = [['gene', 'accession', 'name', 'mw_kda', 'neighbourhood', 'priority', 'ecn_sigma1', 'marker', 'signalling', 'families']];
  state.lookupHits.forEach(function (i) { var b = findBin(state.bins, P.mw[i]); rows.push([P.gene[i], P.acc[i], P.name[i], P.mw[i], binLabel(b), b ? b.prio : '', P.ecn[i], P.marker[i], P.sig[i], P.fam[i]]); });
  download('wb_atlas_lookup_' + state.data.key + '.csv', rows);
}

/* ----- tab 2: MW query ----- */
function candTable(rows) {
  return '<thead><tr><th>Gene</th><th>Accession</th><th>' + mlab(state.data) + '</th><th>Delta (kDa)</th><th>Marker</th><th>Signalling</th><th>Family</th></tr></thead><tbody>' +
    rows.map(function (r) { return '<tr><td>' + esc(r.gene) + '</td><td>' + esc(r.acc) + '</td><td>' + f2(r.mw) + '</td><td>' + fd(r) + '</td><td>' + (r.marker ? 'yes' : 'no') + '</td><td>' + (r.sig ? 'yes' : 'no') + '</td><td>' + esc(r.fam) + '</td></tr>'; }).join('') + '</tbody>';
}
var INTERP = 'High audit priority means that many alternative proteins and common controls share this theoretical molecular weight; it is not evidence that a band is mis-identified or manipulated. ' +
  'Theoretical full-length masses may differ from observed migration (PTMs, cleavage, isoforms); the effective candidate number is a measure of theoretical MW compatibility, not the number of antibody-reactive proteins.';
function runQuery() {
  var q = parseFloat($('qMw').value), sigma = parseFloat($('qSigma').value), delta = parseFloat($('qDelta').value);
  if (!(q >= 0) || !(sigma > 0) || !(delta >= 0)) { $('qInterp').innerHTML = '<p role="alert"><b>Please enter a MW &ge; 0, sigma &gt; 0 and delta &ge; 0.</b></p>'; $('qOut').hidden = false; return; }
  var P = state.data.p, sm = state.idx.sm, b = findBin(state.bins, q);
  var ecn = ecnAt(sm, q, sigma), wc = windowCount(sm, q, delta);
  state.queryRows = nearest(state.idx, q, 25).map(function (x) { return { gene: P.gene[x.i] || '', acc: P.acc[x.i], mw: P.mw[x.i], d: x.d, marker: P.marker[x.i], sig: P.sig[x.i], fam: P.fam[x.i] }; });
  state.lastQuery = { q: q, sigma: sigma, delta: delta, bin: b };
  var S = function (l, v) { return '<div class="stat">' + l + '<b>' + v + '</b></div>'; };
  $('qStats').innerHTML = S('Neighbourhood', esc(binLabel(b))) + S('Priority', b ? badge(b.prio) : 'n/a') +
    S('N / M / S / F', b ? b.N + ' / ' + b.M + ' / ' + b.S + ' / ' + b.F : 'n/a') + S('Audit-burden score', b ? f2(b.score) : 'n/a') + S('Largest score term', b ? scoreTerms(state.data.weights, b).top : 'n/a') +
    S('ECN at ' + q + ' kDa (sigma ' + sigma + ')', f2(ecn)) + S('Proteins within &plusmn;' + delta + ' kDa', wc) +
    S('Proteins within &plusmn;10% (proportional)', relWindowCount(sm, q, 0.10)) + S('Proportional ECN (sigma 3%)', f1(relEcnAt(state.lidx, q, 0.03)));
  $('qInterp').innerHTML = '<h2>Plain-language interpretation</h2><p>' + (b ? 'A band at ' + esc(q) + ' kDa falls in the ' + esc(binLabel(b)) + ' neighbourhood, classed <b>' + esc(PRIO_TXT[b.prio]) + '</b> for audit priority. ' : 'No neighbourhood data for this mass. ') +
    'About ' + wc + ' proteins lie within &plusmn;' + esc(delta) + ' kDa; the effective candidate number is ' + f1(ecn) + '. ' +
    (b && b.markers && b.markers.length ? 'Common loading/compartment markers in this neighbourhood: ' + esc(b.markers.join(', ')) + '. ' : '') + (famText(b) ? 'Largest protein families here: ' + famText(b) + '; members of one family share a domain architecture and hence a similar mass. ' : '') + (b ? 'Largest term of the score: ' + esc(scoreTerms(state.data.weights, b).top) + '. ' : '') + '</p>' + (b ? '<p>' + esc(interpText(state.data)) + '</p>' : '<p>This mass lies outside the range covered by the neighbourhood table, so no priority class is given.</p>') +
    '<p class="muted">Three different counts are shown: N = proteins in the fixed 2-kDa neighbourhood; the &plusmn;delta count = proteins within a hard window centred on the query; ECN = effective number of candidates under the Gaussian kernel (a smooth, entropy-based count that can exceed the hard-window count). The proportional measures use a tolerance that grows with the mass (&plusmn;10%, or sigma = 3% of the mass), which matches how gels resolve proteins; in knockout-validated antibody data they were more consistent with same-size wrong bands than the fixed 1-kDa kernel (64 targets; suggestive). For a claim in a specific cell line, use the "Sample check" tab, which weights candidates by expression and checks whether the claimed protein is expressed.</p>';
  $('qTable').innerHTML = candTable(state.queryRows);
  if (state.claimI != null && state.claimI < P.mw.length) {                       // claimed protein against the band entered or estimated from the ladder
    var ci = state.claimI;
    $('qInterp').innerHTML += '<h2>Claimed protein against this band</h2><p>Band at <b>' + f1(q) + ' kDa</b>, claimed protein <b>' + esc(P.gene[ci] || P.acc[ci]) + '</b> ' +
      '(' + (P.mwth ? (P.msrc && P.msrc[ci] === 1 ? 'measured' : 'predicted') + ' gel mass ' + f1(P.mw[ci]) + ' kDa, theoretical mass ' + f1(P.mwth[ci]) : 'theoretical mass ' + f1(P.mw[ci])) + ' kDa). The band-position test below compares the band with the positions at which this protein can run.</p>' +
      evidenceProfile(state.data, P, state.idx, state.lidx, state.bins, ci, q, '');
  }
  $('qOut').hidden = false;
  drawChart();
}
function landscape(sigma) {
  var k = String(sigma);
  if (!state.cache[k]) state.cache[k] = ecnLandscape(state.idx.sm, sigma, 400, 0.25);
  return state.cache[k];
}
function drawChart() {
  var Q = state.lastQuery; if (!Q) return;
  var cv = $('chart'), dpr = window.devicePixelRatio || 1, W = cv.clientWidth, H = cv.clientHeight;
  if (!W) return;
  cv.width = W * dpr; cv.height = H * dpr;
  var g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
  var cs = getComputedStyle(document.documentElement), col = function (n) { return cs.getPropertyValue(n).trim(); };
  var fg = col('--fg'), line = col('--line');
  var x0 = parseFloat($('zLo').value), x1 = parseFloat($('zHi').value);
  if (!(x0 >= 0)) x0 = 0; if (!(x1 > x0)) x1 = x0 + 1; if (x1 > 400) x1 = 400;
  var L = landscape(Q.sigma), a = Math.max(0, Math.floor(x0 / 0.25)), z = Math.min(L.xs.length - 1, Math.ceil(x1 / 0.25));
  var ymax = 1; for (var i = a; i <= z; i++) if (L.ys[i] > ymax) ymax = L.ys[i];
  var nice = Math.pow(10, Math.floor(Math.log10(ymax))); ymax = Math.ceil(ymax / nice * 1.05 * 2) / 2 * nice * (1);
  ymax = Math.ceil(ymax / (nice / 2)) * (nice / 2);
  var m = { l: 56, r: 12, t: 12, b: 42 }, pw = W - m.l - m.r, ph = H - m.t - m.b;
  var X = function (v) { return m.l + (v - x0) / (x1 - x0) * pw; }, Y = function (v) { return m.t + ph - v / ymax * ph; };
  g.clearRect(0, 0, W, H); g.font = '12px system-ui,sans-serif'; g.fillStyle = fg; g.strokeStyle = line; g.lineWidth = 1;
  // shading of neighbourhood
  if (Q.bin) { g.fillStyle = col('--c-shade'); var sx0 = Math.max(X(Q.bin.lo), m.l), sx1 = Math.min(X(Q.bin.hi), m.l + pw); if (sx1 > sx0) g.fillRect(sx0, m.t, Math.max(sx1 - sx0, 2), ph); }
  // grid and ticks
  g.fillStyle = fg; g.textAlign = 'right'; g.textBaseline = 'middle';
  for (var t = 0; t <= 5; t++) { var yv = ymax * t / 5, yy = Y(yv); g.beginPath(); g.moveTo(m.l, yy); g.lineTo(m.l + pw, yy); g.globalAlpha = .4; g.stroke(); g.globalAlpha = 1; g.fillText(String(Math.round(yv)), m.l - 6, yy); }
  var span = x1 - x0, step = [1, 2, 5, 10, 20, 25, 50, 100].filter(function (s) { return span / s <= 10; })[0] || 100;
  g.textAlign = 'center'; g.textBaseline = 'top';
  for (var xv = Math.ceil(x0 / step) * step; xv <= x1; xv += step) { var xx = X(xv); g.beginPath(); g.moveTo(xx, m.t + ph); g.lineTo(xx, m.t + ph + 4); g.globalAlpha = 1; g.stroke(); g.fillText(String(xv), xx, m.t + ph + 6); }
  g.strokeRect(m.l, m.t, pw, ph);
  g.fillText(isApp(state.data) ? 'Gel (apparent) mass (kDa)' : 'Theoretical molecular weight (kDa)', m.l + pw / 2, H - 16);
  g.save(); g.translate(13, m.t + ph / 2); g.rotate(-Math.PI / 2); g.textBaseline = 'middle'; g.fillText('Effective candidate number', 0, 0); g.restore();
  // curve
  g.save(); g.beginPath(); g.rect(m.l, m.t, pw, ph); g.clip();
  g.strokeStyle = col('--c-line'); g.lineWidth = 2; g.beginPath();
  for (i = a; i <= z; i++) { var px = X(L.xs[i]), py = Y(L.ys[i]); if (i === a) g.moveTo(px, py); else g.lineTo(px, py); }
  g.stroke();
  // query marker (dashed, so not colour-only)
  g.strokeStyle = col('--c-mark'); g.lineWidth = 2; g.setLineDash([6, 4]); g.beginPath(); g.moveTo(X(Q.q), m.t); g.lineTo(X(Q.q), m.t + ph); g.stroke(); g.restore();
  if (Q.q >= x0 && Q.q <= x1) { g.fillStyle = col('--c-mark'); g.textAlign = Q.q > (x0 + x1) / 2 ? 'right' : 'left'; g.textBaseline = 'top'; g.fillText('query ' + Q.q + ' kDa', X(Q.q) + (Q.q > (x0 + x1) / 2 ? -5 : 5), m.t + 3); }
  $('chartCaption').textContent = 'Line: ECN at sigma = ' + Q.sigma + ' kDa (0.25-kDa grid). Dashed vertical line: query MW. Shaded band: the 2-kDa neighbourhood' + (Q.bin ? ' (' + binLabel(Q.bin) + ')' : '') + '.';
}
function claimedSearch() {
  var v = $('qClaim').value, box = $('qClaimHits'); box.innerHTML = ''; state.claimI = null;
  if (!v.trim()) return;
  var P = state.data.p;
  searchProteins(P, v, 8).forEach(function (i) {
    var bt = document.createElement('button'); bt.type = 'button'; bt.setAttribute('role', 'option');
    bt.textContent = (P.gene[i] || P.acc[i]) + ' (' + P.acc[i] + ') ' + f2(P.mw[i]) + ' kDa';
    // a band mass typed in or taken from the ladder is kept, and the band is tested against the claimed protein (band-position test in the profile)
    bt.addEventListener('click', function () { if (!state.bandGiven) $('qMw').value = (Math.round(P.mw[i] * 100) / 100); box.innerHTML = ''; $('qClaim').value = (P.gene[i] || P.acc[i]); state.claimI = i; runQuery(); });
    box.appendChild(bt);
  });
  if (!box.children.length) box.textContent = 'No matches.';
}
function queryCsv() {
  var rows = [['gene', 'accession', 'mw_kda', 'delta_kda', 'marker', 'signalling', 'families']];
  state.queryRows.forEach(function (r) { rows.push([r.gene, r.acc, r.mw, r.d, r.marker, r.sig, r.fam]); });
  download('wb_atlas_query_' + state.data.key + '_' + state.lastQuery.q + 'kDa.csv', rows);
}

/* ----- tab: sample check (human cell lines) ----- */
var SC = { meta: null, human: null, idx: null, lines: {}, sel: null };
function b64u8(s) { var b = atob(s), a = new Uint8Array(b.length); for (var i = 0; i < b.length; i++) a[i] = b.charCodeAt(i); return a; }
function b64f32(s) { var u = b64u8(s); return new Float32Array(u.buffer, u.byteOffset, u.byteLength / 4); }
function sampleInit() {
  if (SC.meta) return Promise.resolve();
  $('sStatus').textContent = 'Loading cell-line data...';
  if (!window.TISSUES) fetchJSON('data/tissues.json').then(function (t) { var b = atob(t.data), u = new Uint8Array(b.length); for (var z = 0; z < b.length; z++) u[z] = b.charCodeAt(z); t.X = u; window.TISSUES = t; }).catch(function () {});
  return Promise.all([fetchJSON('data/celllines/meta.json'), SC.human ? Promise.resolve(SC.human) : fetchJSON('data/human_apparent.json')]).then(function (r) {
    var m = r[0]; SC.human = r[1]; SC.idx = buildIndex(SC.human.p.mw); SC.lidx = buildIndex(SC.human.p.mw.map(Math.log)); SC.bins = SC.human.bins.slice().sort(function (a, b) { return a.lo - b.lo; });
    m.present = b64u8(m.hpa_present); m.med = b64f32(m.median_log2); m.mad = b64f32(m.mad_log2); m.loss = b64f32(m.loss_freq); m.q = b64u8(m.quantiles_u8);
    SC.meta = m;
    $('sLine').innerHTML = m.lines.map(function (l, k) { return '<option value="' + k + '">' + esc(l) + '</option>'; }).join('');
    var dflt = m.lines.indexOf('HeLa'); if (dflt >= 0) $('sLine').value = dflt;
    $('sLineFilter').addEventListener('input', function () {
      var q = norm(this.value), sel = $('sLine'), first = -1;
      Array.prototype.forEach.call(sel.options, function (o) { var hit = !q || norm(o.text).indexOf(q) >= 0; o.hidden = !hit; if (hit && first < 0) first = +o.value; });
      if (first >= 0 && sel.options[sel.value] && sel.options[sel.value].hidden) sel.value = first;
    });
    $('sStatus').textContent = m.lines.length + ' cell lines (Human Protein Atlas RNA, nTPM) loaded, with protein-level data (ProCan mass spectrometry) as a second check for the 669 lines it covers. This tab always uses the human proteome, whatever species is selected above; HeLa is preselected - choose your line. Some lines appear under more than one name (e.g. JURKAT and Jurkat E6.1); results can differ slightly.';
  }).catch(function (e) { $('sStatus').textContent = 'Could not load cell-line data: ' + e.message; });
}
function lineData(k) {
  if (SC.lines[k]) return Promise.resolve(SC.lines[k]);
  return fetch('data/celllines/L' + k + '.bin').then(function (r) { if (!r.ok) throw new Error('cell line file L' + k + ' -> HTTP ' + r.status); return r.arrayBuffer(); })
    .then(function (b) { SC.lines[k] = new Uint8Array(b); return SC.lines[k]; });
}
function lineExp(k) {
  if (!SC.meta || !SC.meta.nn_expected) return Promise.resolve(null);
  SC.exp = SC.exp || {}; if (SC.exp[k]) return Promise.resolve(SC.exp[k]);
  return fetch('data/celllines/X' + k + '.bin').then(function (r) { if (!r.ok) return null; return r.arrayBuffer(); })
    .then(function (b) { if (!b) return null; SC.exp[k] = new Uint8Array(b); return SC.exp[k]; }).catch(function () { return null; });
}
function lofData() {                                                            // Cellosaurus truncating variants (step 73), loaded on demand
  if (SC.lof !== undefined) return Promise.resolve(SC.lof);
  return fetchJSON('data/celllines/lof.json').then(function (d) { SC.lof = d; return d; }).catch(function () { SC.lof = null; return null; });
}
function procanData() {                                                         // lazily load the ProCan bit matrix
  if (SC.pc !== undefined) return Promise.resolve(SC.pc);
  return fetchJSON('data/procan.json').then(function (d) { d.B = b64u8(d.bits); delete d.bits; SC.pc = d; return d; }).catch(function () { SC.pc = null; return null; });
}
function sampleSearch() {
  var box = $('sClaimHits'); box.innerHTML = ''; if (!SC.human) return;
  var P = SC.human.p;
  searchProteins(P, $('sClaim').value, 8).forEach(function (i) {
    var bt = document.createElement('button'); bt.type = 'button'; bt.className = 'chip'; bt.setAttribute('role', 'option');
    bt.textContent = (P.gene[i] || P.acc[i]) + ' (' + f2(P.mw[i]) + ' kDa)';
    bt.addEventListener('click', function () { SC.sel = i; $('sClaim').value = P.gene[i] || P.acc[i]; $('sMw').value = Math.round(P.mw[i] * 100) / 100; box.innerHTML = ''; });
    box.appendChild(bt);
  });
  if (!box.children.length && $('sClaim').value.trim()) box.textContent = 'No matching human protein (try the gene symbol, e.g. CDH1).';
}
function runSample() {
  if (!SC.meta) return;
  var P = SC.human.p, m = SC.meta, i = SC.sel;
  if (i == null) { var h = searchProteins(P, $('sClaim').value, 1); if (!h.length) { $('sStatus').textContent = 'Choose the claimed protein first.'; return; } i = SC.sel = h[0]; }
  var k = +$('sLine').value, q = parseFloat($('sMw').value), qEntered = !isNaN(q) && Math.abs(q - P.mw[i]) > 0.005; if (isNaN(q)) q = P.mw[i];
  Promise.all([lineData(k), lineExp(k), procanData(), lofData()]).then(function (LX) {
    var L = LX[0], X = LX[1], PCD = LX[2], LOF = LX[3], n = m.n_proteins, out = '', S = function (l, v) { return '<div class="stat">' + l + '<b>' + v + '</b></div>'; };
    var lof = LOF && LOF.lines[k] ? LOF.lines[k][i] : null, flagG = !!(lof && lof[0] === 1);
    var lofHtml = lof ? '<div class="interp"><p><b>' + (flagG ? 'Genetic loss recorded (Cellosaurus): ' : 'Truncating variant recorded on one allele (Cellosaurus): ') + '</b>' + esc(lof[1]) + '. ' +
      (flagG ? 'Both copies of the gene are affected, so no full-length protein is expected in this line even where its RNA is present (as for the BAX frameshifts of Jurkat cells). Ask for evidence that the line expresses the protein, or for an explanation of the band.'
        : 'Only one allele is recorded as affected, so the protein may still be made; check the antibody and the line if the band is unexpected.') +
      '</p><p class="muted">Genetic deficiencies of this kind underlie the documented erroneous reports of protein expression in cell lines (S. David, preprint), which drew on the same records, so these annotations do not provide an independent test of that set. Cellosaurus records only published variants and does not cover every line.</p></div>' : '';
    var b = findBin(SC.bins, P.mw[i]);
    out += '<div class="stats">' + S('Claimed protein', esc(P.gene[i] || P.acc[i]) + ' (' + f2(P.mw[i]) + ' kDa)') + S('Cell line', esc(m.lines[k])) + S('MW neighbourhood', b ? badge(b.prio) : 'n/a') + '</div>';
    if (m.problematic && m.problematic[m.lines[k]]) {                          // category-specific Cellosaurus note
      var pc = (m.problematic_category || {})[m.lines[k]] || '';
      out += '<div class="interp"><p><b>' + (pc === 'misidentified/contaminated' ? 'Cell line registered as misidentified or contaminated (Cellosaurus):</b> ' : pc === 'misclassified' ? 'Cell line registered as misclassified (Cellosaurus; tumour type, not cell identity):</b> ' : 'Cellosaurus note on this cell line:</b> ') +
        esc(m.problematic[m.lines[k]]) + (pc === 'misidentified/contaminated' ? ' A claim made in this line may reflect what the cells actually are rather than the blot; ask for cell-line authentication (STR profile). This is a cell-line issue, not evidence about the blot or the authors.' :
        pc === 'misclassified' ? ' The cells are what they are called, so this does not affect which proteins they express; only the stated tumour type is wrong.' : '') + '</p></div>';
    }
    var stxt = 'No Human Protein Atlas RNA data for this protein in ' + esc(m.lines[k]) + '.';
    if (!m.present[i]) {
      out += '<div class="interp"><p>No Human Protein Atlas RNA data for this protein; the expression check is not available.</p></div>' + lofHtml;
      if (flagG) stxt = esc(m.lines[k]) + ': no RNA data; <b>flagged (genetic loss recorded in Cellosaurus)</b>: ask for evidence that this line expresses the protein.';
    } else {
      var v = L[i] / 16, ntpm = Math.pow(2, v) - 1, qrow = m.q.subarray(i * 101, i * 101 + 101);
      var f = claimFeatures(v, qrow, m.med[i], m.mad[i], m.loss[i]), s = claimScore(m.model, f), flagT = s >= m.model.flag_threshold;
      var nnm = m.nn_expected, res = (X && nnm) ? nnResidual(L[i], X[i]) : null, flagN = res !== null && res < nnm.threshold_residual_log2, flag = flagT || flagN || flagG;
      var expN = res !== null ? Math.pow(2, X[i] / 16) - 1 : null;
      var which = [flagT ? 'trained score' : '', flagN ? 'neural expected-expression check' : '', flagG ? 'genetic loss recorded in Cellosaurus' : ''].filter(Boolean).join(' + ');
      stxt = esc(m.lines[k]) + ': ' + f1(ntpm) + ' nTPM (percentile ' + Math.round(100 * f[1]) + '% among cell lines); implausibility score ' + s.toFixed(2) + (flagT ? ' (flag)' : '') +
        (res !== null ? '; neural expected level ' + f1(expN) + ' nTPM (observed/expected ' + Math.pow(2, res).toFixed(2) + (flagN ? ', flag' : '') + ')' : '') +
        (flag ? ' - <b>flagged (' + which + ')</b>: ask for evidence that this line expresses the protein.' : ' - not flagged.');
      out += '<div class="stats">' + S('RNA level in this line', f1(ntpm) + ' nTPM') + S('Percentile among 1,206 lines', Math.round(100 * f[1]) + '%') +
        S('Implausibility score (trained)', s.toFixed(2) + (flagT ? ' (flag)' : '')) +
        S('Expected in this line (neural network)', res !== null ? f1(expN) + ' nTPM; observed/expected ' + Math.pow(2, res).toFixed(2) + (flagN ? ' (flag)' : '') + (Math.abs(res - nnm.threshold_residual_log2) < 0.0625 ? ' (borderline: within the storage resolution of the threshold)' : '') : 'not modelled') +
        S('Recorded genetic loss (Cellosaurus)', flagG ? 'yes, both alleles (flag)' : lof ? 'one allele only' : 'none recorded') + '</div>' + lofHtml +
        '<p class="muted">How to read the two expression numbers: the implausibility score runs from 0 to 1 and a <b>higher</b> score means a less plausible claim (flag at ' + m.model.flag_threshold.toFixed(2) + ' or above); the observed/expected ratio compares the measured RNA level with the level the rest of the line\'s transcriptome predicts, and a <b>lower</b> ratio means a less plausible claim (flag below ' + (nnm ? Math.pow(2, nnm.threshold_residual_log2).toFixed(2) : '0.46') + ').</p>';
      out += '<div class="interp"><p>' + (flag ? '<b>Verdict: check this claim (' + which + ').</b> ' : '') + (res !== null ? (flagN
        ? 'The rest of this cell line\'s transcriptome predicts about ' + f1(expN) + ' nTPM for this gene, but only ' + f1(ntpm) + ' nTPM is measured (' + Math.pow(2, res).toFixed(2) + ' times the expected level): ' + (ntpm < 5 ? 'the gene looks lost or silenced in this line. ' : 'the gene is expressed, but well below what the rest of this line predicts' + (Math.abs(res - nnm.threshold_residual_log2) < 0.0625 ? ' (borderline: close to the threshold)' : '') + '; confirm that the antibody detects the protein in this line. ')
        : 'The measured level is consistent with what the rest of this line\'s transcriptome predicts (' + f1(expN) + ' nTPM expected). ') : '') + '</p><p>' + (flagT
        ? 'Trained score: the claimed protein is expressed unusually little in this cell line (' + f1(ntpm) + ' nTPM; only ' + Math.round(100 * f[1]) + '% of the ' + m.lines.length.toLocaleString() + ' cell lines have a lower level). Documented erroneous reports of protein expression (S. David, preprint) score like this. Ask for evidence that the line expresses the protein (e.g. knockout/knockdown control, positive control lysate) before accepting the band.'
        : ntpm < 1 ? '<b>Low RNA, below the flag threshold.</b> The claimed protein\'s RNA is barely detected in this line (' + f1(ntpm) + ' nTPM), but similarly low levels are common for this protein across cell lines, so the model does not flag it. Consider asking for a positive control.'
        : 'Trained score: the claimed protein is detectably expressed in this cell line at the RNA level (' + f1(ntpm) + ' nTPM) and the score does not flag it.') +
        '</p><p class="muted">The "MW neighbourhood" class above describes how crowded the ' + (P.mwth ? 'gel-mass' : 'theoretical mass') + ' region is and is the same for every cell line (most proteins are in crowded regions); the expression check is specific to this claim and is the more informative of the two.' +
        '</p><p class="muted">Score = logistic model trained on 230 documented erroneous reports of protein expression (25 protein-cell line combinations in cell lines with genetic deletions or inactivating mutations; S. David, preprint) against the same proteins in other lines; held-out (leave-one-protein-out) AUC ' +
        m.model.cv_leave_one_protein_out.AUC.toFixed(2) + '. The flag is set so that 10% of claims in unselected cell lines are flagged; with each protein held out in turn, ' +
        Math.round(100 * m.model.cv_leave_one_protein_out.sensitivity_at_10pct) + '% of the documented combinations were flagged.' + (m.nn_expected ? ' Neural expected-expression check: a denoising autoencoder learnt, from all ' + m.lines.length.toLocaleString() + ' cell lines and 12,000 genes, what each line should express; it never saw the documented claims (label-free), and each line\'s expected values come from a network that did not see that line. A claim is flagged when the observed level is below ' + Math.pow(2, m.nn_expected.threshold_residual_log2).toFixed(2) + ' times the expected level (a threshold that flags 10% of claims in unselected lines); it flagged ' + Math.round(100 * m.nn_expected.sensitivity_at_10pct) + '% of the documented combinations (' + Math.round(100 * m.nn_expected.claim_weighted_sensitivity_at_10pct) + '% of the claims). Genes with little variation across lines are not modelled. Expression cannot reveal a protein lost through a mutation that leaves the transcript in place; such losses are shown from Cellosaurus where recorded.' : '') +
        ' RNA is not protein, and a low score is not proof that a claim is correct.</p></div>';
    }
    var pcc = procanCall(PCD, k, i);                                             // optional protein-level second check
    if (pcc) {
      var pct = pcc.state === 'detected' ? 'quantified (ProCan line ' + esc(pcc.line) + ')' : pcc.state === 'low' ? '<b>not quantified, or in its lowest 10%</b> (ProCan line ' + esc(pcc.line) + ')'
        : pcc.state === 'noprot' ? 'this protein is not quantified in any ProCan line' : 'this cell line is not in ProCan';
      var pst = PCD.check || {};
      out += '<div class="stats">' + S('Protein level in this line (ProCan mass spectrometry; optional second check)', pct) + '</div>' +
        (pcc.state === 'low' ? '<div class="interp"><p><b>Protein-level flag (second opinion):</b> ' + esc(P.gene[i] || P.acc[i]) + ' was not quantified, or was among its lowest 10% of levels, in the ProCan proteome of this line. ' +
          (pst.sens ? 'In the documented claims that could be compared, this rule flagged ' + Math.round(100 * pst.sens) + '% (RNA rule ' + Math.round(100 * pst.sens_rna) + '%), but it also flags ' + Math.round(100 * pst.ref) + '% of unselected claims (RNA ' + Math.round(100 * pst.ref_rna) + '%), ' : '') +
          'because mass spectrometry misses low-abundance proteins. Use it with the RNA check, not instead of it; absence from ProCan is not proof that the protein is absent.</p></div>' : '') +
        '<p class="muted">' + esc(PCD.source) + '.</p>';
    }
    var sig = parseFloat($('sSigma').value) || 1, wc = weightedCandidates(SC.idx, L, q, sig, i, 10), all = ecnAt(SC.idx.sm, q, sig);
    var obsm = P.obs && P.obs[i] > 0 ? P.obs[i] : null;
    if (P.mwth && Math.abs(q - P.mw[i]) > 0.1 * P.mw[i]) out += '<p class="interp"><b>Note:</b> the band mass entered (' + f2(q) + ' kDa) differs by more than 10% from where this protein runs on SDS-PAGE (' + f1(P.mw[i]) + ' kDa, ' + (P.msrc && P.msrc[i] === 1 ? 'measured' : 'predicted') + '; theoretical ' + f2(P.mwth[i]) + ' kDa). Check that the band, not a modified or processed form, is what is claimed.</p>';
    else if (!P.mwth && Math.abs(q - P.mw[i]) > 0.1 * P.mw[i]) out += '<p class="interp"><b>Note:</b> the band mass entered (' + f2(q) + ' kDa) differs by more than 10% from the theoretical mass (' + f2(P.mw[i]) + ' kDa)' + (obsm ? '; the observed SDS-PAGE mass of this protein is ' + f1(obsm) + ' kDa' : '') + '. Check that the band, not a modified or processed form, is what is claimed.</p>';
    else if (!P.mwth && obsm && Math.abs(obsm - P.mw[i]) > 0.1 * P.mw[i]) out += '<p class="interp"><b>Note:</b> this protein runs at about ' + f1(obsm) + ' kDa on SDS-PAGE (PUMBA), not at its theoretical ' + f2(P.mw[i]) + ' kDa; consider entering the band mass you see.</p>';
    out += '<h2>Proteins expressed in ' + esc(m.lines[k]) + ' that could give a band at ' + f2(q) + ' kDa</h2>' +
      '<p class="muted">The claimed protein itself (' + esc(P.gene[i] || P.acc[i]) + ') is excluded from this list and from the weighted ECN.</p>' +
      '<div class="stats">' + S('ECN, whole proteome', f1(all)) + S('ECN, weighted by expression in this line', f1(wc.ecn)) + S('Expressed (>= 1 nTPM) within ' + f1(4 * sig) + ' kDa', wc.nExpressed) + '</div>' +
      '<div class="tablewrap"><table><thead><tr><th>Gene</th><th>MW (kDa)</th><th>Delta (kDa)</th><th>nTPM in line</th><th>Share of weight</th><th>Tags</th></tr></thead><tbody>' +
      wc.top.map(function (x) { return '<tr><td>' + esc(P.gene[x.i] || P.acc[x.i]) + '</td><td>' + f2(P.mw[x.i]) + '</td><td>' + fd(x) + '</td><td>' + f1(x.ntpm) + '</td><td>' + (100 * x.share).toFixed(1) + '%</td><td>' + tags(P, x.i) + '</td></tr>'; }).join('') +
      '</tbody></table></div><p class="muted">Weights combine ' + (P.mwth ? 'gel-mass (apparent, measured or predicted)' : 'theoretical-mass') + ' compatibility (Gaussian, sigma = ' + f1(sig) + ' kDa) with RNA abundance in the chosen line. Enter the band mass you see if it differs.</p>';
    out += evidenceProfile({ key: 'human' }, P, SC.idx, SC.lidx, SC.bins, i, qEntered ? q : 0, stxt, m.lines[k]);
    $('sOut').innerHTML = out; $('sOut').hidden = false; $('sStatus').textContent = '';
  }).catch(function (e) { $('sStatus').textContent = 'Error: ' + e.message; });
}

/* ----- ladder calibration (in the band-query tab) ----- */
function runLadder() {
  var pairs = $('lPairs').value.split(/\n/).map(function (s) { return s.trim().split(/[\s,;\t]+/).map(parseFloat); }).filter(function (r) { return r.length >= 2 && r[0] > 0 && isFinite(r[1]); });
  var d = parseFloat($('lBand').value), out = $('lOut');
  var fit = ladderFit(pairs);
  if (!fit) { out.innerHTML = '<p role="alert"><b>Enter at least three ladder bands as "kDa distance" lines (distance from the top of the gel in mm, pixels or Rf).</b></p>'; out.hidden = false; return; }
  if (!isFinite(d)) { out.innerHTML = '<p role="alert"><b>Enter the migration distance of the band of interest.</b></p>'; out.hidden = false; return; }
  var r = ladderPredict(fit, d), q = ladderP2P(pairs, d); state.ladderKda = q.kda;
  var dev = Math.abs(r.kda / q.kda - 1);
  out.innerHTML = '<div class="stats"><div class="stat">Apparent mass (point-to-point)<b>' + f1(q.kda) + ' kDa</b></div>' +
    '<div class="stat">Between the markers<b>' + (q.extrapolated ? 'outside the ladder' : q.upper + ' and ' + q.lower + ' kDa') + '</b></div>' +
    '<div class="stat">Whole-ladder straight-line fit<b>' + f1(r.kda) + ' kDa (R&sup2; = ' + fit.r2.toFixed(3) + ', ' + fit.n + ' bands)</b></div></div>' +
    (q.extrapolated ? '<p role="alert"><b>The band lies outside the ladder range; the estimate is an extrapolation and may be badly wrong.</b></p>' : '') +
    (dev > 0.10 ? '<p><b>The two methods differ by ' + Math.round(100 * dev) + '%</b>: the ladder is curved on a semi-log plot, and the point-to-point estimate, which uses only the neighbouring markers, is the more reliable (see below).</p>' : '') +
    '<p class="muted">The apparent mass is interpolated on a semi-log scale between the two marker bands that bracket the band, as in the point-to-point method of gel-analysis software. On 14 openly licensed blots (YCharOS and Human Protein Atlas), held-out markers were predicted within 10% in 80% of cases (median error 2.9%), and Human Protein Atlas band sizes were reproduced with a median difference of 2.8%; a single straight line through all markers (95% prediction interval ' + f1(r.lo) + '-' + f1(r.hi) + ' kDa here) was less accurate (median error 10.7%). The estimate is valid only within one gel; pre-stained ladders can run differently from unstained proteins, and the gel system and percentage affect migration.</p>' +
    '<button type="button" id="lUse">Use ' + f1(q.kda) + ' kDa as the band mass</button>';
  out.hidden = false;
  $('lUse').addEventListener('click', function () { $('qMw').value = Math.round(state.ladderKda * 100) / 100; state.bandGiven = true; runQuery(); });
}

/* ----- ladder: positions measured by clicking on a blot image (the image stays in the browser) ----- */
var LI = { img: null, marks: [], band: null, mode: 'markers' };
function liMasses() { return ($('lImgKda').value.match(/[0-9]+(?:\.[0-9]+)?/g) || []).map(parseFloat).filter(function (x) { return x > 0; }); }
function liDraw() {
  var cv = $('lImgCanvas'); if (!LI.img) return;
  var g = cv.getContext('2d'); g.drawImage(LI.img, 0, 0);
  var lw = Math.max(1, Math.round(cv.width / 600)), fs = Math.max(11, Math.round(cv.width / 45));
  g.font = 'bold ' + fs + 'px system-ui,sans-serif'; g.textBaseline = 'bottom';
  LI.marks.forEach(function (m) {
    g.strokeStyle = '#0a6ebd'; g.lineWidth = lw; g.setLineDash([]); g.beginPath(); g.moveTo(0, m.y); g.lineTo(cv.width, m.y); g.stroke();
    g.fillStyle = '#0a6ebd'; g.fillText(m.kda + ' kDa', m.x + 6, m.y - 2);
  });
  if (LI.band !== null) {
    g.strokeStyle = '#c0392b'; g.lineWidth = lw; g.setLineDash([8 * lw, 5 * lw]); g.beginPath(); g.moveTo(0, LI.band.y); g.lineTo(cv.width, LI.band.y); g.stroke(); g.setLineDash([]);
    g.fillStyle = '#c0392b'; g.fillText('band of interest', LI.band.x + 6, LI.band.y - 2);
  }
}
function liSync() {
  $('lPairs').value = LI.marks.map(function (m) { return m.kda + ' ' + m.y.toFixed(1); }).join('\n');
  $('lBand').value = LI.band !== null ? LI.band.y.toFixed(1) : '';
  var M = liMasses(), st = $('lImgStatus');
  if (!LI.img) st.textContent = 'No image loaded.';
  else if (LI.mode === 'markers') st.textContent = M.length ? (LI.marks.length < M.length ? 'Click the ' + M[LI.marks.length] + '-kDa marker band (' + (LI.marks.length + 1) + ' of ' + M.length + ').' : 'All ' + M.length + ' markers placed; now click the band of interest.') : 'Type the marker masses first.';
  else st.textContent = LI.band !== null ? 'Band of interest at ' + LI.band.y.toFixed(1) + ' px. Press "Estimate mass".' : 'Click the band of interest.';
  $('lImgMk').setAttribute('aria-pressed', LI.mode === 'markers'); $('lImgBd').setAttribute('aria-pressed', LI.mode === 'band');
  liDraw();
}
function liClick(e) {
  if (!LI.img) return;
  var cv = $('lImgCanvas'), r = cv.getBoundingClientRect(), x = (e.clientX - r.left) * cv.width / r.width, y = (e.clientY - r.top) * cv.height / r.height;
  if (LI.mode === 'markers') {
    var M = liMasses(); if (!M.length) { $('lImgStatus').textContent = 'Type the marker masses first (top to bottom).'; return; }
    if (LI.marks.length >= M.length) { LI.mode = 'band'; liSync(); return; }
    LI.marks.push({ kda: M[LI.marks.length], x: x, y: y }); if (LI.marks.length === M.length) LI.mode = 'band';
  } else LI.band = { x: x, y: y };
  liSync();
}
function initLadderImage() {
  $('lImgFile').addEventListener('change', function () {
    var f = this.files && this.files[0]; if (!f) return;
    var url = URL.createObjectURL(f), im = new Image();
    im.onload = function () { var cv = $('lImgCanvas'); cv.width = im.naturalWidth; cv.height = im.naturalHeight; cv.hidden = false;
      var maxW = (cv.parentNode && cv.parentNode.clientWidth) || 800, maxH = 0.75 * (window.innerHeight || 800), sc = Math.min(maxW / im.naturalWidth, maxH / im.naturalHeight, 4);   // whole blot visible: at most 75% of the window height, enlarged at most 4x
      cv.style.width = Math.max(1, Math.round(im.naturalWidth * sc)) + 'px'; LI.img = im; LI.marks = []; LI.band = null; LI.mode = 'markers'; liSync(); };
    im.onerror = function () { $('lImgStatus').textContent = 'This file could not be read as an image.'; };
    im.src = url;
  });
  $('lImgCanvas').addEventListener('click', liClick);
  $('lImgKda').addEventListener('input', liSync);
  $('lImgMk').addEventListener('click', function () { LI.mode = 'markers'; liSync(); });
  $('lImgBd').addEventListener('click', function () { LI.mode = 'band'; liSync(); });
  $('lImgUndo').addEventListener('click', function () { if (LI.mode === 'band' && LI.band !== null) LI.band = null; else if (LI.marks.length) { LI.marks.pop(); LI.mode = 'markers'; } liSync(); });
  $('lImgClr').addEventListener('click', function () { LI.marks = []; LI.band = null; LI.mode = 'markers'; liSync(); });
}

/* ----- tab 3: bins ----- */
var BCOLS0 = [['lo', 'Range (kDa)'], ['N', 'N'], ['M', 'M'], ['S', 'S'], ['F', 'F'], ['score', 'Score'], ['prio', 'Priority']];
var TCOLS = [['T0', 'T0', 'no antibody catalogued and none tested for western blot'], ['T1', 'T1', 'antibodies catalogued, none tested for western blot'],
             ['T2', 'T2', 'tested for western blot without support'], ['T3', 'T3', 'supported for western blot at the predicted size (Human Protein Atlas)'],
             ['T4', 'T4', 'independently validated (Human Protein Atlas enhanced validation or YCharOS knockout)']];
function bcols() { return BCOLS0.concat(state.data && state.data.p.abtier ? TCOLS : [], [['markers', 'Marker genes']]); }
var PRANK = { high: 0, elevated: 1, routine: 2 };
function filteredBins() {
  var pr = $('fPrio').value, lo = parseFloat($('fLo').value), hi = parseFloat($('fHi').value);
  var rows = state.bins.filter(function (b) { return (!pr || b.prio === pr) && (isNaN(lo) || b.hi > lo) && (isNaN(hi) || b.lo < hi); });
  var k = state.sort.key, d = state.sort.dir;
  rows.sort(function (a, b) {
    var x = k === 'prio' ? PRANK[a.prio] - PRANK[b.prio] : k === 'markers' ? a.markers.length - b.markers.length : a[k] - b[k];
    return (x || a.lo - b.lo) * d;
  });
  return rows;
}
function renderBins() {
  if (!state.data) return;
  var rows = filteredBins();
  $('binsCount').textContent = rows.length + ' of ' + state.bins.length + ' neighbourhoods';
  var tiers = !!state.data.p.abtier;
  var th = bcols().map(function (c) {
    var s = state.sort.key === c[0], asc = state.sort.dir === 1;
    return '<th aria-sort="' + (s ? (asc ? 'ascending' : 'descending') : 'none') + '"' + (c[2] ? ' title="Proteins in antibody-evidence tier ' + c[1] + ': ' + c[2] + '"' : '') + '><button type="button" data-k="' + c[0] + '">' + c[1] + (s ? (asc ? ' ▲' : ' ▼') : '') + '</button></th>';
  }).join('');
  $('binsTable').innerHTML = '<thead><tr>' + th + '</tr></thead><tbody>' + rows.map(function (b) {
    return '<tr><td>' + b.lo + '-' + b.hi + '</td><td>' + b.N + '</td><td>' + b.M + '</td><td>' + b.S + '</td><td>' + b.F + '</td><td>' + f2(b.score) + '</td><td>' + badge(b.prio) + '</td>' + (tiers ? [0, 1, 2, 3, 4].map(function (t) { return '<td>' + b['T' + t] + '</td>'; }).join('') : '') + '<td>' + esc((b.markers || []).join(', ')) + '</td></tr>';
  }).join('') + '</tbody>';
}
function binsCsv() {
  var tiers = !!state.data.p.abtier;
  var rows = [['lo_kda', 'hi_kda', 'N', 'M', 'S', 'F', 'score', 'priority'].concat(tiers ? ['T0', 'T1', 'T2', 'T3', 'T4'] : [], ['marker_genes'])];
  filteredBins().forEach(function (b) { rows.push([b.lo, b.hi, b.N, b.M, b.S, b.F, b.score, b.prio].concat(tiers ? [b.T0, b.T1, b.T2, b.T3, b.T4] : [], [(b.markers || []).join(';')])); });
  download('wb_atlas_neighbourhoods_' + state.data.key + '.csv', rows);
}

/* ----- tab 4: about ----- */
function renderAbout() {
  $('aboutText').innerHTML =
'<h2>What this tool is</h2><p>WB-IntegrityAtlas groups proteome entries by molecular weight (MW) in 2-kDa neighbourhoods (for human by default on the <b>apparent (gel)</b> mass, measured or predicted; otherwise on the <b>theoretical</b> mass) and flags neighbourhoods where a western-blot protein-identity claim deserves more supporting evidence. Manuscript: <i>Beyond Image Duplication: A Proteome-Scale Framework for Auditing Western Blot Protein-Identity Claims</i> (Dwivedi &amp; Vijay, Scientific Reports). Code and data: <a href="https://github.com/MrityunjayCEGLAB/WBintegrityAtlas_ScientificReports" rel="noopener">github.com/MrityunjayCEGLAB/WBintegrityAtlas_ScientificReports</a>.</p>' +
'<h2>What it is not</h2><ul><li>It is an <b>evidence-prioritisation aid</b>, not a misconduct detector.</li><li>It does not examine images, antibodies, tissues or experiments.</li><li>A high priority is not evidence that a band is mis-identified or manipulated.</li></ul>' +
'<h2>Definitions</h2><ul>' +
'<li><b>Gaussian compatibility weight</b> of protein j for query mass q: w<sub>j</sub> = exp(-0.5 ((M<sub>j</sub> - q)/sigma)<sup>2</sup>), using only proteins with |M<sub>j</sub> - q| &le; 4 sigma; p<sub>j</sub> = w<sub>j</sub>/sum(w).</li>' +
'<li><b>Entropy</b> H = -sum p<sub>j</sub> ln p<sub>j</sub>; <b>effective candidate number</b> ECN = exp(H) (0 if no protein is within the cutoff).</li>' +
'<li><b>Hard-window count</b>: number of proteins with |M<sub>j</sub> - q| &le; delta. Defaults: sigma = 1 kDa, delta = 2 kDa.</li>' +
'<li><b>Audit-burden score</b> of a 2-kDa bin = 0.05 &times; min(N, 400) + 5.0 &times; M + 1.5 &times; S + 0.75 &times; F, where N = number of proteins, M = common loading/compartment markers, S = signalling-prefix proteins, F = number of distinct audit-relevant protein families.</li>' +
'<li><b>Priority classes</b>: high = top 10% of bin scores, elevated = next 15%, routine = the rest (precomputed in the data files).</li></ul>' +
'<h2>Why a neighbourhood is high priority, and how to combine the layers</h2><p>The priority class is not the output of a trained model: it is a count. Each neighbourhood scores points for its proteins (0.05 each, at most 20), common markers (5 each), signalling proteins (1.5 each) and protein families (0.75 each), and the top 10% of scores are high priority. The views show the points of each term and the largest one. Crowding has a biological cause: proteins of one family share a domain architecture and hence a similar mass, so large families pile up in particular neighbourhoods - for example 340 of the 884 proteins at 34-36 kDa are class A G-protein-coupled receptors (329 of them olfactory receptors), small GTPases sit at 21-26 kDa, histones at 12-16 kDa, and protein kinases, G-alpha subunits and actins at 40-44 kDa. Each neighbourhood view names its largest families.</p>' +
'<p>The layers answer different questions and therefore do not contradict each other. <b>Mass priority</b> (routine, elevated, high): how many proteins could give a band of this size. <b>Antibody tier</b> (T0-T4; antibody evidence only): whether an antibody has been shown to tell the claimed protein from them. <b>Sample check</b> (cell line): whether the protein can be present at all. Read them together: high priority with T3-T4 - the antibody evidence covers the crowding, so check that the antibody used is the validated one; high priority with T0-T2 - a specificity control (knockout, knockdown or orthogonal method) is most needed; routine priority with T0-T2 - few proteins could be confused, but the antibody is still unproven; a sample flag - ask whether the line expresses the protein, whatever the other layers say. Ask for further evidence whenever any layer calls for it.</p>' +
'<h2>Data provenance</h2><p>UniProt reference proteomes: human UP000005640, chicken UP000000539, cow UP000009136, fruit fly UP000000803, mouse UP000000589, yeast UP000002311. Mouse is also provided restricted to Swiss-Prot (reviewed) entries. All numbers shown come from the JSON files in the <code>data/</code> folder.</p>' +
'<h2>Sample check and observed masses</h2><p>The <b>Sample check</b> tab tests a claim against the cell line used: the claimed protein\'s RNA level among 1,206 Human Protein Atlas cell lines, an implausibility score trained on 230 documented erroneous reports of protein expression in cell lines with genetic deletions or mutations (S. David, preprint; held-out AUC 0.84), a label-free neural expected-expression check (a denoising autoencoder trained on all cell lines, without the claims, that predicts what each line should express; it flagged 18 of the 25 documented protein-cell line combinations at a 10% flag rate), truncating variants of the gene recorded in Cellosaurus for the line (a loss that leaves the RNA in place, such as the BAX frameshifts of Jurkat cells, is invisible to the expression checks), where the line is in ProCan-DepMapSanger (669 of the lines), whether the protein was quantified there by mass spectrometry (an optional second check that catches more documented claims than RNA but also flags more unselected ones, because mass spectrometry misses low-abundance proteins), and the expressed proteins that could give a band of that mass. In a replay of documented claims this check was informative where the molecular-weight priority alone was not. Protein views show the observed SDS-PAGE mass where measured (PUMBA; Mylonas et al. 2023), per cell line (HCT116, HEK293, HeLa, K562, U2OS) and with any reproducible additional band, and the number of catalogued commercial antibodies for the protein and for its neighbours within &plusmn;10% of the band (Antibodypedia via UniProt). For the 1,712 proteins with no Antibodypedia entry, antibodies listed elsewhere are shown instead (Antibody Registry RRIDs, Human Protein Atlas, CPTC, ABCD; found for 523 of them). In documented relabelling cases both proteins were usually well studied (the source had a median of 2,248 catalogued antibodies, against about 161 for random proteins of the same mass), and 7 of 38 sources were loading controls; most sources were not of similar mass, so these lists prompt questions rather than predict the source. The profile also marks &ldquo;missing proteins&rdquo; (UniProt PE2-PE4: never confirmed at the protein level), lists proteins that share an antigen or epitope sequence with the claimed protein, and the Sample check warns when the claimed cell line is registered in Cellosaurus as misidentified or contaminated.</p>' +
'<h2>Evidence profile, proportional tolerance and ladder tool</h2><ul>' +
'<li><b>Evidence profile</b> (protein view and Sample check): the claim is described along separate lines - mass crowding, where the protein runs on SDS-PAGE, independent antibody evidence, sample context and what to ask the authors for - instead of one score. The request list follows published western-blot reporting recommendations (Gilda et al. 2015, PLoS ONE; Kroon et al. 2022, PLoS Biol).</li>' +
'<li><b>Where it runs</b>: measured PUMBA mass where available; otherwise a <i>predicted</i> apparent mass from a sequence-based model trained on 7,648 PUMBA proteins (gradient boosting averaged with a neural network that reads a protein-language-model (ESM-2) summary of each sequence; cross-validated: 84% instead of 63% of proteins within 10% of the observed mass), shown with an 80% range and labelled as a prediction.</li>' +
'<li><b>Independent antibody evidence</b>: Human Protein Atlas western-blot verification and official YCharOS knockout-cell calls (Only Good Antibodies data feed). Vendor datasheet images are not used: thousands of them have been reported as manipulated (Leslie, Science 2026).</li>' +
'<li><b>Proportional tolerance</b>: proteins within &plusmn;10% of the band mass and an ECN with sigma = 3% of the mass. Gels resolve masses roughly on a log scale; in knockout-validated antibody data these measures were more consistent with same-size wrong bands than the fixed 1-kDa kernel (64 targets; suggestive).</li>' +
'<li><b>Ladder tool</b> (band-query tab): the apparent mass of a band is interpolated on a semi-log scale between the two marker bands that bracket it (point-to-point calibration); a straight-line fit through all markers is shown as a check. Marker and band positions can be typed or read by clicking on an image of the blot, which stays in the browser. On 14 openly licensed blots, held-out markers were predicted with a median error of 2.9%.</li></ul>' +
'<h2>Why antibody evidence matters</h2><p>A western blot identifies a protein only through the antibody that detects it. A band at the expected mass shows that the antibody bound a protein of about that size, not that it bound the claimed protein, and many proteins share any given mass. Antibody specificity is therefore the link that turns a band into a protein identification, and it fails often enough to matter: in knockout tests of 602 commercial antibodies (YCharOS), 13% gave a band of the expected size that persisted when the target gene was deleted, so the band came from another protein (4% of recombinant, 13% of monoclonal and 20% of polyclonal antibodies). Specificity also depends on the application and the sample, so validation for western blotting is what counts for a blot.</p>' +
'<p>The Explorer therefore shows, for every human protein:</p><ul>' +
'<li><b>Antibody-evidence tier</b> (T0-T4): whether any antibody is catalogued, whether one has been tested for western blotting, and whether one has been validated independently (Human Protein Atlas enhanced validation or a supportive YCharOS knockout test). Only about 1.8% of human proteins reach T4, so for most proteins the specificity of the antibody used has to be shown in the paper itself.</li>' +
'<li><b>Western-blot-validated antibodies</b> from the Human Protein Atlas, YCharOS, ENCODE and the Protein Capture Reagents Program, with examples, so that the antibody named in a paper (RRID, catalogue number) can be compared with them.</li>' +
'<li><b>Antibody availability</b> (Antibodypedia, the Antibody Registry and other catalogues): proteins without any catalogued antibody need the antibody used to be identified and validated; the loading controls and antibody-rich proteins of similar mass show which blots are most readily at hand in a laboratory. In documented relabelling cases both proteins were usually well studied (sources: median 2,248 catalogued antibodies, against about 161 for random proteins of the same mass).</li>' +
'<li><b>Shared antigen or epitope sequences</b>: other proteins that contain the same short sequence as a known immunogen or epitope, and so could be recognised by the same antibody; those of similar mass could give a band of the same size.</li>' +
'<li><b>Missing proteins</b> (no protein-level evidence in UniProt): a blot claiming one of them rests entirely on the antibody.</li></ul>' +
'<p>These lines describe public evidence about antibodies against the protein, not the antibody actually used in a paper; they indicate what to ask for (antibody identity, a specificity control), not whether a blot is correct.</p>' +
'<h2>Caveats</h2><ul><li>The default human dataset uses apparent (gel) masses: measured on SDS-PAGE (PUMBA) where available, otherwise predicted; the gel scale depends on the gel system and ladder. The "human" dataset and the other species use theoretical full-length masses, as in the manuscript tables; observed migration can differ (PTMs, cleavage, isoforms, complexes).</li><li>Not tissue- or antibody-specific: the ECN measures MW compatibility, not the number of antibody-reactive proteins.</li><li>Scores are not comparable across species or datasets.</li><li>Priority classes are percentile-based, so about 10% of bins are "high" by design in every dataset.</li></ul>';
}

/* ----- init ----- */
function init() {
  initTabs(); renderAbout();
  $('lookupForm').addEventListener('submit', function (e) { e.preventDefault(); if (state.data) runLookup(); });
  $('lookupTable').addEventListener('click', function (e) { var tr = e.target.closest('tr.hit'); if (tr) openDetail(+tr.dataset.i); });
  $('lookupTable').addEventListener('keydown', function (e) { var tr = e.target.closest('tr.hit'); if (tr && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); openDetail(+tr.dataset.i); } });
  $('lookupCsv').addEventListener('click', lookupCsv);
  $('qRun').addEventListener('click', function () { if (state.data) runQuery(); });
  ['qMw', 'qSigma', 'qDelta'].forEach(function (id) { $(id).addEventListener('keydown', function (e) { if (e.key === 'Enter' && state.data) runQuery(); }); });
  $('qMw').addEventListener('input', function () { state.bandGiven = $('qMw').value.trim() !== ''; });   // a typed band mass is kept when a claimed protein is chosen
  $('qClaim').addEventListener('input', function () { if (state.data) claimedSearch(); });
  $('qCsv').addEventListener('click', queryCsv);
  $('lRun').addEventListener('click', runLadder);
  initLadderImage();
  ['zLo', 'zHi'].forEach(function (id) { $(id).addEventListener('input', drawChart); });
  $('zReset').addEventListener('click', function () { $('zLo').value = 0; $('zHi').value = 150; drawChart(); });
  ['fPrio', 'fLo', 'fHi'].forEach(function (id) { $(id).addEventListener('input', renderBins); });
  $('binsCsv').addEventListener('click', binsCsv);
  $('tab-sample').addEventListener('click', sampleInit);
  $('sClaim').addEventListener('input', function () { SC.sel = null; $('sMw').value = ''; sampleSearch(); });
  $('sRun').addEventListener('click', runSample);
  $('sMw').addEventListener('keydown', function (e) { if (e.key === 'Enter') runSample(); });
  $('binsTable').addEventListener('click', function (e) {
    var b = e.target.closest('button[data-k]'); if (!b) return;
    var k = b.dataset.k; state.sort = { key: k, dir: state.sort.key === k ? -state.sort.dir : (k === 'lo' ? 1 : -1) };
    renderBins(); var nb = $('binsTable').querySelector('button[data-k="' + k + '"]'); if (nb) nb.focus();
  });
  window.addEventListener('resize', drawChart);
  $('dataset').addEventListener('change', function () { loadDataset(this.value); });
  fetchJSON('data/index.json').then(function (list) {
    state.datasets = list;
    $('dataset').innerHTML = list.map(function (d) { return '<option value="' + esc(d.key) + '">' + esc(d.label || (d.species + ' (' + d.key + ')')) + '</option>'; }).join('');
    return loadDataset(list[0].key);
  }).catch(showLoadError);
}
init();

})(typeof self !== 'undefined' ? self : this);
