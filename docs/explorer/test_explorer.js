'use strict';
// Pure node, no dependencies. Usage: node test_explorer.js
var fs = require('fs'), path = require('path');
var core = require('./app.js');
var fail = 0, maxRel = 0, strict = 0, ECN_TOL = 1e-4, ROUND = 0.0006;
fs.readdirSync(path.join(__dirname, 'data')).filter(function (f) { return f.endsWith('.json') && f !== 'index.json'; }).forEach(function (f) {
  var d = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', f), 'utf8'));
  var rc = d.reference_checks; if (!rc) return;
  var idx = core.buildIndex(d.p.mw), n = 0;
  Object.keys(rc).forEach(function (k) {
    var mr = /^ecnrel3_at_([0-9.]+)$/.exec(k);
    if (mr) { var lidx = core.buildIndex(d.p.mw.map(Math.log)), gr = core.relEcnAt(lidx, parseFloat(mr[1]), 0.03), rr = Math.abs(gr - rc[k]) / rc[k], okr = rr <= ECN_TOL; n++; if (!okr) fail++;
      console.log((okr ? 'PASS ' : 'FAIL ') + d.key + ' ' + k + ' (proportional ECN) expected=' + rc[k] + ' got=' + gr); return; }
    var m = /^(ecn_sigma1|window_count_pm2)_at_([0-9.]+)$/.exec(k); if (!m) return;
    var q = parseFloat(m[2]), exp = rc[k], got, ok;
    // data/*.json store masses rounded to 0.001 kDa (max error 0.0005 kDa), whereas the python
    // reference numbers used full-precision masses. Strict 1e-6 / exact equality is therefore not attainable
    // from the exported data; we check (a) ECN within ECN_TOL relative, (b) window count lies within the
    // range implied by the rounding (window +-0.0005 kDa). Strict deviations are printed as info.
    if (m[1] === 'ecn_sigma1') { got = core.ecnAt(idx.sm, q, 1); var rel = Math.abs(got - exp) / Math.abs(exp); ok = rel <= ECN_TOL; maxRel = Math.max(maxRel, rel); strict += rel <= 1e-6 ? 0 : 1; }
    else { got = core.windowCount(idx.sm, q, 2); var lo = core.windowCount(idx.sm, q, 2 - ROUND), hi = core.windowCount(idx.sm, q, 2 + ROUND); ok = exp >= lo && exp <= hi; strict += got === exp ? 0 : 1; }
    n++; if (!ok) fail++;
    console.log((ok ? 'PASS ' : 'FAIL ') + d.key + ' ' + k + ' expected=' + exp + ' got=' + got);
  });
  // precomputed per-protein ECN consistency (sample)
  var bad = 0, step = Math.max(1, Math.floor(d.n / 200));
  for (var i = 0; i < d.n; i += step) { var g = core.ecnAt(idx.sm, d.p.mw[i], 1); if (Math.abs(g - d.p.ecn[i]) > 1 + 1e-4 * g) bad++; }
  console.log((bad ? 'FAIL ' : 'PASS ') + d.key + ' sampled p.ecn consistency (rounded ints), mismatches=' + bad); if (bad) fail++;
  // bin score formula
  var sb = 0; d.bins.forEach(function (b) { if (Math.abs(core.auditScore(d.weights, b.N, b.M, b.S, b.F) - b.score) > 0.01) sb++; });
  var st = 0; d.bins.forEach(function (b) { var t = core.scoreTerms(d.weights, b), sum = t.terms.reduce(function (a, x) { return a + x[1]; }, 0); if (Math.abs(sum - b.score) > 0.01 || t.topPts < Math.max.apply(null, t.terms.map(function (x) { return x[1]; }))) st++; });
  console.log((st ? 'FAIL ' : 'PASS ') + d.key + ' score terms sum to the score and the leading term is the largest, mismatches=' + st); if (st) fail++;
  console.log((sb ? 'FAIL ' : 'PASS ') + d.key + ' bin score formula, mismatches=' + sb); if (sb) fail++;
});
// Sample check (cell lines): JS feature/score functions must reproduce the python reference values (same quantised data)
var cmPath = path.join(__dirname, 'data', 'celllines', 'meta.json');
if (fs.existsSync(cmPath)) {
  var cm = JSON.parse(fs.readFileSync(cmPath, 'utf8'));
  var u8 = function (s) { return new Uint8Array(Buffer.from(s, 'base64')); }, f32 = function (s) { var b = Buffer.from(s, 'base64'); return new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.length)); };
  var Q = u8(cm.quantiles_u8), MED = f32(cm.median_log2), MAD = f32(cm.mad_log2), LOSS = f32(cm.loss_freq);
  var lineFile = function (k) { return new Uint8Array(fs.readFileSync(path.join(__dirname, 'data', 'celllines', 'L' + k + '.bin'))); };
  cm.reference_checks.forEach(function (r) {
    var L = lineFile(r.line_index), i = r.protein_index;
    var f = core.claimFeatures(L[i] / 16, Q.subarray(i * 101, i * 101 + 101), MED[i], MAD[i], LOSS[i]), s = core.claimScore(cm.model, f);
    var ok = Math.abs(s - r.score) < 1e-5; if (!ok) fail++;
    console.log((ok ? 'PASS ' : 'FAIL ') + 'sample check score ' + r.gene + ' in ' + r.line + ': js=' + s.toFixed(6) + ' py=' + r.score.toFixed(6));
  });
  var hum = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human.json'), 'utf8')), hidx = core.buildIndex(hum.p.mw);
  (cm.weighted_ecn_checks || []).forEach(function (r) {
    var wc = core.weightedCandidates(hidx, lineFile(r.line_index), r.q, 1, -1, 5), rel = Math.abs(wc.ecn - r.ecn_weighted) / r.ecn_weighted, ok = rel < 1e-3; if (!ok) fail++;
    console.log((ok ? 'PASS ' : 'FAIL ') + 'expression-weighted ECN ' + r.line + ' at ' + r.q + ' kDa: js=' + wc.ecn.toFixed(3) + ' py=' + r.ecn_weighted.toFixed(3) + ' (6-decimal mass rounding in JSON)');
  });
  // neural expected-expression check: JS residual from L<k>.bin and X<k>.bin must equal the python reference; flags as documented
  if (cm.nn_expected) {
    var expFile = function (k) { return new Uint8Array(fs.readFileSync(path.join(__dirname, 'data', 'celllines', 'X' + k + '.bin'))); };
    cm.nn_expected.reference_checks.forEach(function (r) {
      var res = core.nnResidual(lineFile(r.line_index)[r.protein_index], expFile(r.line_index)[r.protein_index]), ok = res !== null && Math.abs(res - r.residual) < 1e-9; if (!ok) fail++;
      console.log((ok ? 'PASS ' : 'FAIL ') + 'neural expected-expression residual ' + r.gene + ' in ' + r.line + ': js=' + res + ' py=' + r.residual + (res < cm.nn_expected.threshold_residual_log2 ? ' (flag)' : ''));
    });
    var okn = core.nnResidual(10, 255) === null; if (!okn) fail++; console.log((okn ? 'PASS ' : 'FAIL ') + 'neural check returns null for genes that are not modelled');
    var okf = fs.readdirSync(path.join(__dirname, 'data', 'celllines')).filter(function (f) { return /^X\d+\.bin$/.test(f); }).length === cm.lines.length; if (!okf) fail++;
    console.log((okf ? 'PASS ' : 'FAIL ') + 'one neural expected-expression file per cell line (' + cm.lines.length + ')');
  }
}
// ladder calibration: exact semi-log ladder must be recovered; known interval behaviour
(function () {
  var lad = [[250, 8], [150, 15], [100, 22], [75, 28], [50, 37], [37, 45], [25, 56], [20, 62]].map(function (r) { return [Math.pow(10, 2.6 - 0.025 * r[1]), r[1]]; });
  var f = core.ladderFit(lad), p = core.ladderPredict(f, 40), exp = Math.pow(10, 2.6 - 0.025 * 40);
  var ok = Math.abs(p.kda - exp) / exp < 1e-9 && f.r2 > 0.999999 && !p.extrapolated && core.ladderPredict(f, 80).extrapolated; if (!ok) fail++;
  console.log((ok ? 'PASS ' : 'FAIL ') + 'ladder fit recovers an exact semi-log ladder (40 -> ' + p.kda.toFixed(4) + ' kDa, expected ' + exp.toFixed(4) + ')');
  var noisy = [[250, 8.5], [150, 14.6], [100, 22.4], [75, 27.6], [50, 37.5], [37, 44.6], [25, 56.3], [20, 61.8]], g = core.ladderFit(noisy), q = core.ladderPredict(g, 40);
  ok = q.lo < q.kda && q.kda < q.hi && g.r2 > 0.98; if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'ladder fit with noise: ' + q.kda.toFixed(1) + ' kDa [' + q.lo.toFixed(1) + '-' + q.hi.toFixed(1) + '], R2=' + g.r2.toFixed(4));
  ok = core.ladderFit([[100, 10], [50, 20]]) === null; if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'ladder fit refuses fewer than 3 bands');
  // point-to-point semi-log estimate: real ladders measured on 14 openly licensed blots (expected values computed in Python)
  var P2P = [{"img": "01_PARK7", "pairs": [[72.0, 104.5], [42.0, 147.5], [24.0, 209.5], [15.0, 253.5]], "y": 213.0, "p2p": 23.119286}, {"img": "02_CSNK2A1", "pairs": [[130.0, 80.5], [75.0, 116.5], [48.0, 155.5], [35.0, 186.5], [20.0, 238.4]], "y": 165.3, "p2p": 43.438699}, {"img": "03_STXBP1", "pairs": [[180.0, 92.0], [100.0, 131.5], [63.0, 177.0], [35.0, 252.5], [20.0, 320.0]], "y": 170.4, "p2p": 67.366998}, {"img": "04_MSN", "pairs": [[245.0, 72.5], [135.0, 114.5], [100.0, 146.5], [75.0, 172.5], [63.0, 196.5], [48.0, 230.5], [35.0, 268.5], [25.0, 303.5], [17.0, 337.5]], "y": 183.1, "p2p": 69.441317}, {"img": "05_NR3C1", "pairs": [[270.0, 75.5], [175.0, 96.5], [130.0, 116.5], [95.0, 139.5], [66.0, 160.3], [52.0, 188.5], [37.0, 229.5], [30.0, 258.5], [16.0, 305.5]], "y": 137.4, "p2p": 97.75997}, {"img": "06_KIF5A", "pairs": [[245.0, 105.0], [100.0, 154.0], [48.0, 223.5], [25.0, 295.0]], "y": 139.5, "p2p": 130.365115}, {"img": "07_PLCG2", "pairs": [[245.0, 80.5], [135.0, 102.5], [75.0, 143.5], [48.0, 191.5], [25.0, 264.5]], "y": 99.9, "p2p": 144.851515}, {"img": "08_RHOA", "pairs": [[229.0, 20.6], [112.0, 65.8], [84.0, 104.0], [48.0, 170.4], [32.0, 250.0], [27.0, 294.8], [17.0, 372.6]], "y": 317.1, "p2p": 23.646946}, {"img": "09_PKM", "pairs": [[250.0, 30.6], [130.0, 56.3], [95.0, 84.2], [72.0, 110.6], [55.0, 143.2], [36.0, 199.9], [28.0, 236.0], [17.0, 318.6], [11.0, 376.0]], "y": 132.6, "p2p": 60.033798}, {"img": "10_HSP90AA1", "pairs": [[250.0, 15.4], [130.0, 44.5], [95.0, 76.1], [72.0, 103.5], [55.0, 138.9], [36.0, 199.0], [28.0, 236.6], [17.0, 316.5], [11.0, 379.9]], "y": 79.5, "p2p": 91.787716}, {"img": "11_MSH2", "pairs": [[219.0, 24.3], [111.0, 69.6], [83.0, 101.0], [32.0, 217.9], [26.0, 281.3], [17.0, 349.4]], "y": 68.6, "p2p": 112.677653}, {"img": "12_LGALS1", "pairs": [[230.0, 14.9], [110.0, 56.1], [82.0, 93.7], [49.0, 155.8], [32.0, 231.0], [26.0, 272.4], [18.0, 346.8]], "y": 377.1, "p2p": 15.49648}, {"img": "13_ENO1", "pairs": [[250.0, 45.1], [130.0, 67.6], [95.0, 97.0], [72.0, 124.5], [55.0, 155.1], [36.0, 209.1], [28.0, 246.6], [17.0, 322.0], [11.0, 377.0]], "y": 170.3, "p2p": 48.814984}, {"img": "14_CAD", "pairs": [[250.0, 29.2], [130.0, 86.0], [95.0, 124.4], [72.0, 162.5], [55.0, 190.5], [36.0, 250.1], [28.0, 284.5], [17.0, 347.4], [10.0, 407.4]], "y": 18.5, "p2p": 282.773937}];
  var worst = 0; P2P.forEach(function (c) { var r = core.ladderP2P(c.pairs, c.y); worst = Math.max(worst, Math.abs(r.kda / c.p2p - 1)); });
  ok = worst < 1e-5; if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'point-to-point ladder estimate equals the Python reference on 14 real blots (max rel diff ' + worst.toExponential(1) + ')');
  var syn = core.ladderP2P([[250, 8], [150, 15], [100, 22], [75, 28], [50, 37], [37, 45], [25, 56], [20, 62]], 40);
  ok = Math.abs(syn.kda - Math.pow(10, Math.log10(50) + (Math.log10(37) - Math.log10(50)) * 3 / 8)) < 1e-9 && syn.upper === 50 && syn.lower === 37 && !syn.extrapolated && core.ladderP2P([[100, 10], [50, 20]], 30).extrapolated;
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'point-to-point interpolation between bracketing markers and extrapolation flag');
})();
// evidence-profile fields present and consistent in human.json
(function () {
  var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human.json'), 'utf8')), p = h.p, n = p.mw.length, bad = 0;
  ['obs', 'pa', 'palo', 'pahi', 'abs', 'abt', 'ogs', 'ogl', 'ogn'].forEach(function (k) { if (!p[k] || p[k].length !== n) bad++; });
  for (var i = 0; i < n && !bad; i++) { if (p.pa[i] > 0 && !(p.palo[i] <= p.pa[i] && p.pa[i] <= p.pahi[i])) bad++; if (p.abs[i] > p.abt[i]) bad++; }
  if (bad) fail++; console.log((bad ? 'FAIL ' : 'PASS ') + 'human evidence-profile fields (predicted mass interval ordered; HPA supported <= tested)');
})();
// apparent-mass human dataset: theoretical masses kept, measured entries equal the PUMBA value, same protein order as human.json
(function () {
  var fa = path.join(__dirname, 'data', 'human_apparent.json'); if (!fs.existsSync(fa)) return;
  var a = JSON.parse(fs.readFileSync(fa, 'utf8')), h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human.json'), 'utf8')), p = a.p, n = p.mw.length, bad = 0, meas = 0;
  if (a.mass_basis !== 'apparent' || !p.mwth || !p.msrc || n !== h.p.mw.length) bad++;
  for (var i = 0; i < n && !bad; i++) {
    if (p.acc[i] !== h.p.acc[i] || Math.abs(p.mwth[i] - h.p.mw[i]) > 1e-6) bad++;
    if (p.msrc[i] === 1) { meas++; if (Math.abs(p.mw[i] - p.obs[i]) > 0.051) bad++; } else if (Math.abs(p.mw[i] - p.pa[i]) > 0.051) bad++;
  }
  if (bad) fail++; console.log((bad ? 'FAIL ' : 'PASS ') + 'human_apparent: theoretical kept, measured = PUMBA (' + meas + '), predicted = model value, order matches human.json');
  var core2 = core, idx = core2.buildIndex(p.mw), win = core2.windowCount(idx.sm, 36, 2), winT = core2.windowCount(core2.buildIndex(h.p.mw).sm, 36, 2);
  console.log('INFO proteins within +-2 kDa of 36 kDa: gel scale ' + win + ' vs theoretical ' + winT);
})();
// antibody availability and PUMBA masses per cell line / additional bands
(function () {
  ['human.json', 'human_apparent.json'].forEach(function (fn) {
    var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', fn), 'utf8')), p = h.p, n = p.mw.length, bad = 0;
    ['abn', 'pcl', 'pxb'].forEach(function (k) { if (!p[k] || p[k].length !== n) bad++; });
    for (var i = 0; i < n && !bad; i++) { if (!(p.abn[i] >= 0)) bad++; if (p.pcl[i] && !/^[A-Za-z0-9]+:[0-9.]+(;[A-Za-z0-9]+:[0-9.]+)*$/.test(p.pcl[i])) bad++; if (p.pxb[i] && !/^[0-9.]+\(\d+\)(;[0-9.]+\(\d+\))*$/.test(p.pxb[i])) bad++; }
    var withAb = p.abn.filter(function (x) { return x > 0; }).length, ok = !bad && withAb > 0.85 * n && withAb < 0.95 * n;
    if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + fn + ' antibody counts and PUMBA per-line/extra-band strings well formed (' + withAb + ' of ' + n + ' proteins with antibodies)');
  });
  var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human.json'), 'utf8')), p = h.p, idx = core.buildIndex(p.mw);
  var g = p.gene.indexOf('CASP3'), av = core.antibodyAvailability(p, idx, g, 31.6), ok = av && av.own === p.abn[g] && av.n > 1000 && av.nab <= av.n && av.nwide <= av.nab && av.rank >= 1 && av.rank <= av.n + 1 &&
    av.markers.every(function (x) { return x[1] > 0; }) && av.top.length === 5 && av.top[0][1] >= av.top[4][1];
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'antibodyAvailability(CASP3 at 31.6 kDa): own ' + (av && av.own) + ', rank ' + (av && av.rank) + ' of ' + (av && av.n + 1) + ', markers ' + (av && av.markers.map(function (x) { return x[0]; }).join(',')));
  // the antibody window and the crowding window are the same +-10% window (self counted only if inside)
  var bad2 = 0; [[g, 31.6], [g, 46.0], [p.gene.indexOf('GAPDH'), 37.0], [p.gene.indexOf('SLC7A11'), 46.0]].forEach(function (x) {
    var j = x[0], q = x[1], selfIn = (p.mw[j] >= 0.9 * q && p.mw[j] <= 1.1 * q) ? 1 : 0, av2 = core.antibodyAvailability(p, idx, j, q);
    if (av2.n !== core.relWindowCount(idx.sm, q, 0.10) - selfIn) bad2++; });
  ok = !bad2; if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'antibody window equals the +-10% crowding window (self subtracted only when inside)');
  var l = p.gene.indexOf('LAMP1'), pl = core.pumbaLines(p, l); ok = pl && pl.lines.length === 5 && pl.lines.some(function (x) { return core.lineKey(x[0]) === core.lineKey('HeLa'); });
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'pumbaLines(LAMP1): ' + (pl && pl.lines.map(function (x) { return x[0] + ' ' + x[1]; }).join(', ')));
  var a = p.gene.indexOf('APP'), pa = core.pumbaLines(p, a); ok = pa && pa.bands.length >= 1 && pa.bands[0][1] >= 2;
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'pumbaLines(APP) additional band: ' + (pa && pa.bands.map(function (x) { return x[0] + ' kDa (' + x[1] + ' runs)'; }).join(', ')));
})();
// protein existence, shared antigen/epitope sequences, problematic cell lines
(function () {
  var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human_apparent.json'), 'utf8')), p = h.p, n = p.mw.length, bad = 0, miss = 0, withXr = 0;
  if (!p.pe || p.pe.length !== n || !p.xr || p.xr.length !== n) bad++;
  for (var i = 0; i < n && !bad; i++) {
    if (!(p.pe[i] >= 1 && p.pe[i] <= 5)) bad++; if (p.pe[i] >= 2 && p.pe[i] <= 4) miss++;
    if (p.xr[i]) { withXr++; if (!/^[^:;]+:[0-9.]+:[AE]+(;[^:;]+:[0-9.]+:[AE]+)*$/.test(p.xr[i])) bad++; }
  }
  var ok = !bad && miss > 1000 && miss < 2000 && withXr > 3000;
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'protein existence (missing proteins: ' + miss + ') and shared-sequence fields well formed (' + withXr + ' proteins with partners)');
  var g = p.pe[p.gene.indexOf('GAPDH')]; ok = g === 1; if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'GAPDH has protein-level evidence (PE' + g + ')');
  var m = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'celllines', 'meta.json'), 'utf8'));
  ok = m.problematic && Object.keys(m.problematic).length > 50 && Object.keys(m.problematic).every(function (k) { return m.lines.indexOf(k) >= 0; }) && !m.problematic['HeLa'] && !!m.problematic['SH-SY5Y'];
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'problematic cell lines: ' + (m.problematic ? Object.keys(m.problematic).length : 0) + ' HPA lines flagged (SH-SY5Y yes, HeLa no)');
})();
// tissue expression, antibody-evidence tier, detected modifications/isoforms
(function () {
  var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human_apparent.json'), 'utf8')), p = h.p, n = p.mw.length, bad = 0;
  var t = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'tissues.json'), 'utf8')), X = Buffer.from(t.data, 'base64');
  var ok = t.n_proteins === n && X.length === n * t.tissues.length && t.tissues.length >= 40;
  var ia = p.gene.indexOf('ALB'), li = t.tissues.indexOf('liver'); ok = ok && li >= 0 && Math.pow(2, X[ia * t.tissues.length + li] / 16) - 1 > 1000;
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'tissues.json: ' + t.tissues.length + ' tissues aligned with the protein order; ALB high in liver');
  if (!p.abtier || p.abtier.length !== n) bad++; else for (var i = 0; i < n; i++) if (!(p.abtier[i] >= 0 && p.abtier[i] <= 4)) { bad++; break; }
  if (!p.pt || p.pt.length !== n) bad++; else for (var j = 0; j < n; j++) if (p.pt[j] && !/^([NOLUP]\d+(,[NOLUP]\d+)*)?(\|[^:;|]+:[0-9.]+(;[^:;|]+:[0-9.]+)*)?$/.test(p.pt[j])) { bad++; break; }
  ok = !bad && p.abtier[p.gene.indexOf('GAPDH')] >= 3;
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'antibody tier (0-4) and detected-forms fields well formed; GAPDH tier ' + (p.abtier ? p.abtier[p.gene.indexOf('GAPDH')] : '?'));
})();
// other antibody sources (Antibody Registry, HPA, CPTC, ABCD) only for proteins without an Antibodypedia entry
(function () {
  ['human.json', 'human_apparent.json'].forEach(function (fn) {
    var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', fn), 'utf8')), p = h.p, n = p.mw.length, bad = 0, nx = 0;
    if (!p.abx || p.abx.length !== n) bad++;
    else for (var i = 0; i < n; i++) if (p.abx[i]) { nx++;
      if (p.abn[i] > 0 || !/^[a-z]+=[^;=]*(;[a-z]+=[^;=]*)*$/.test(p.abx[i])) { bad++; break; }
      var o = core.otherAntibodies(p, i); if (!o || !(o.r > 0 || o.h.length || o.c || o.a)) { bad++; break; } }
    var g = p.gene.indexOf('GNG5B'), o2 = g >= 0 ? core.otherAntibodies(p, g) : null, ok = !bad && nx > 100 && o2 && o2.h.indexOf('HPA043651') >= 0 && core.otherAntibodies(p, p.gene.indexOf('TP53')) === null;
    if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + fn + ' other antibody sources well formed and only where Antibodypedia lists none (' + nx + ' proteins; GNG5B lists HPA043651)');
  });
})();
// ProCan protein-level check in the Explorer agrees with the matrix used by wb_check_claim.py --procan; shared-sequence parser
(function () {
  var zlib = require('zlib'), mf = path.join(__dirname, '..', '..', 'revision_R1', 'results', '30_procan_sample_check', 'procan_detected_matrix.tsv.gz');
  var PC = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'procan.json'), 'utf8')); PC.B = Buffer.from(PC.bits, 'base64');
  var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human.json'), 'utf8')), p = h.p;
  var m = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'celllines', 'meta.json'), 'utf8'));
  var ok = PC.B.length === PC.n_lines * PC.row_bytes && PC.cols.length === PC.n_cols && Object.keys(PC.hpa_to_row).length > 500, checked = 0, bad = 0;
  if (fs.existsSync(mf)) {
    var rows = zlib.gunzipSync(fs.readFileSync(mf)).toString('utf8').split('\n'), hdr = rows[0].split('\t'), byName = {};
    rows.slice(1).forEach(function (r) { if (r) { var f = r.split('\t'); byName[f[0]] = f; } });
    var lmap = {}; fs.readFileSync(mf.replace('procan_detected_matrix.tsv.gz', 'procan_line_map.tsv'), 'utf8').split('\n').slice(1).forEach(function (r) { var f = r.split('\t'); if (f[1] === 'HPA' && f[3]) lmap[f[0]] = f[3]; });
    ['BAX', 'TP53', 'CASP3', 'GAPDH', 'CDH1', 'VHL'].forEach(function (g) {
      var i = p.gene.indexOf(g), acc = p.acc[i].split('-')[0], c = hdr.indexOf(acc);
      m.lines.forEach(function (ln, k) {
        var r = core.procanCall(PC, k, i), f = byName[lmap[ln] || '\u0000'];
        if (!f) { if (r.state !== 'noline') bad++; return; }
        if (c < 0) { if (r.state !== 'noprot') bad++; return; }
        checked++; if ((f[c] === '1') !== (r.state === 'detected')) bad++;
      });
    });
  } else console.log('INFO ProCan matrix not found; agreement with the matrix not checked');
  ok = ok && !bad && (checked > 1000 || !fs.existsSync(mf));
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'ProCan protein-level check: ' + PC.n_lines + ' lines, ' + PC.n_cols + ' proteins, ' + Object.keys(PC.hpa_to_row).length + ' HPA lines matched; ' + checked + ' line-protein calls agree with the step-30 matrix (' + bad + ' disagreements)');
  var hs = core.sharedSeqs(p, p.gene.indexOf('HSPA1A')), tp = core.sharedSeqs(p, p.gene.indexOf('TP53'));
  ok = hs.length > 0 && hs.every(function (x) { return x.g && x.m > 0 && /^[AE]+$/.test(x.s); }) && tp.length === 0;
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'shared-sequence parser: HSPA1A ' + hs.length + ' partners, TP53 none');
})();
// western-blot-validated antibodies well formed; TP53 has YCharOS-tested antibodies
(function () {
  ['human.json', 'human_apparent.json'].forEach(function (fn) {
    var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', fn), 'utf8')), p = h.p, n = p.mw.length, bad = 0, nv = 0;
    if (!p.abv || p.abv.length !== n) bad++;
    else for (var i = 0; i < n; i++) if (p.abv[i]) { nv++; var w = core.wbValidated(p, i);
      if (!(w.n > 0 && w.n <= w.h + w.y + w.e + w.p && w.x.length >= 1 && w.x.length <= 5) || !/^n=\d+;h=\d+;y=\d+;e=\d+;p=\d+;x=/.test(p.abv[i])) { bad++; break; } }
    var tp = core.wbValidated(p, p.gene.indexOf('TP53')), ok = !bad && nv > 5000 && nv < 8000 && tp.y > 0 && core.wbValidated(p, p.gene.indexOf('TRDD1')).n === 0;
    if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + fn + ' western-blot-validated antibodies well formed (' + nv + ' proteins; TP53 ' + tp.n + ', YCharOS ' + tp.y + ')');
  });
})();
// known fragments well formed; PARP1 carries the 89-kDa caspase fragment and the PROTOMAP flag
(function () {
  var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', 'human_apparent.json'), 'utf8')), p = h.p, n = p.mw.length, bad = 0, nk = 0;
  if (!p.kf || p.kf.length !== n) bad++;
  else for (var i = 0; i < n; i++) if (p.kf[i]) { nk++; if (!/^P?\|(\d+\.\d:[MTU]+(;\d+\.\d:[MTU]+)*)?$/.test(p.kf[i])) { bad++; break; }
    var k = core.knownFragments(p, i); if (k.f.some(function (x) { return !(x.m >= 10); })) { bad++; break; } }
  var pa = core.knownFragments(p, p.gene.indexOf('PARP1')), ok = !bad && nk > 8000 && pa.protomap && pa.f.some(function (x) { return Math.abs(x.m - 89) < 0.5; });
  if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'known fragments well formed (' + nk + ' proteins; PARP1 89-kDa fragment and PROTOMAP flag)');
})();
// mouse gel masses transferred from human orthologues only where PUMBA did not measure the mouse protein
(function () {
  ['mouse.json', 'mouse_swissprot.json'].forEach(function (fn) {
    var h = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', fn), 'utf8')), p = h.p, n = p.mw.length, bad = 0, np_ = 0;
    if (!p.pa || p.pa.length !== n || !p.palo || !p.pahi) bad++;
    else for (var i = 0; i < n; i++) if (p.pa[i] > 0) { np_++; if (p.obs[i] > 0 || !(p.palo[i] <= p.pa[i] && p.pa[i] <= p.pahi[i])) { bad++; break; } }
    var ok = !bad && np_ > 5000 && !!h.pa_how;
    if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + fn + ' predicted gel masses from human orthologues (' + np_ + ' proteins; none where measured)');
  });
})();
console.log('INFO max relative ECN deviation vs reference = ' + maxRel.toExponential(2) + '; checks not strictly equal (1e-6 / exact) = ' + strict + ' (caused by 0.001-kDa mass rounding in the JSON)');
// Antibody Registry records for every human protein (full export)
(function () {
  ['human.json', 'human_apparent.json'].forEach(function (fn) {
    var p = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', fn), 'utf8')).p, n = p.mw.length;
    var ok = p.abr && p.abr.length === n && p.abr.every(function (x) { return Number.isInteger(x) && x >= 0; }) && p.abr[p.gene.indexOf('TP53')] > 1000 &&
      p.abr.filter(function (x) { return x > 0; }).length > 15000;
    if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + fn + ' Antibody Registry counts for every protein (TP53: ' + (p.abr ? p.abr[p.gene.indexOf('TP53')] : '?') + ')');
  });
})();
// antibody-evidence tiers per neighbourhood (Neighbourhoods tab): the five counts add up to N and agree with a direct count
(function () {
  ['human.json', 'human_apparent.json'].forEach(function (fn) {
    var d = JSON.parse(fs.readFileSync(path.join(__dirname, 'data', fn), 'utf8')), p = d.p, idx = core.buildIndex(p.mw), bad = 0, t3 = 0, all = 0;
    d.bins.forEach(function (b) {
      var c = core.binTierCounts(idx, p.abtier, b.lo, b.hi), direct = [0, 0, 0, 0, 0];
      for (var i = 0; i < p.mw.length; i++) if (p.mw[i] >= b.lo && p.mw[i] < b.hi) direct[p.abtier[i]]++;
      if (c.reduce(function (x, y) { return x + y; }, 0) !== b.N || c.join() !== direct.join()) bad++;
      t3 += c[3] + c[4]; all += b.N;
    });
    var ok = bad === 0 && all === p.mw.length;
    if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + fn + ' antibody tiers per neighbourhood add up to N in all ' + d.bins.length + ' neighbourhoods (T3-T4: ' + t3 + ' of ' + all + ' proteins)');
  });
})();
// genetic check: Cellosaurus truncating variants (lof.json, step 73) are read identically by the Explorer and wb_check_claim.py
(function () {
  var fs = require('fs'), path = require('path'), cp = require('child_process');
  var meta = JSON.parse(fs.readFileSync(path.join(__dirname, 'data/celllines/meta.json'), 'utf8')), lof = JSON.parse(fs.readFileSync(path.join(__dirname, 'data/celllines/lof.json'), 'utf8'));
  var H = JSON.parse(fs.readFileSync(path.join(__dirname, 'data/human_apparent.json'), 'utf8')).p;
  [['BAX', 'JURKAT', 1], ['STK11', 'A-549', 1], ['PTEN', 'BT-549', 0], ['GAPDH', 'HeLa', null]].forEach(function (c) {
    var i = H.gene.indexOf(c[0]), k = meta.lines.indexOf(c[1]), rec = (lof.lines[k] || {})[i], expect = c[2];
    var out = cp.execFileSync('python3', [path.join(__dirname, '../../wb_check_claim.py'), c[0], c[1]], { encoding: 'utf8' });
    var cliFlag = /Genetic record \(Cellosaurus\):.*-> biallelic: flag/.test(out), cliAny = /Genetic record \(Cellosaurus\)/.test(out);
    var ok = expect === null ? (!rec && !cliAny) : (rec && rec[0] === expect && cliFlag === (expect === 1) && cliAny);
    if (!ok) fail++; console.log((ok ? 'PASS ' : 'FAIL ') + 'genetic check ' + c[0] + ' in ' + c[1] + ': lof.json ' + (rec ? (rec[0] ? 'biallelic' : 'one allele') : 'none') + ', command line ' + (cliFlag ? 'flag' : cliAny ? 'note' : 'none'));
  });
})();
console.log(fail ? fail + ' FAILURES' : 'ALL PASSED'); process.exit(fail ? 1 : 0);
