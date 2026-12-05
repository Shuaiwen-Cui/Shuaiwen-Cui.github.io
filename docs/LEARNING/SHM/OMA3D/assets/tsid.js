/* OMA 3D explainer engine: numerics (run live in the browser) + three.js scene + step panel.
   Bilingual (zh / en) and two modes: 'thesis' (TinySysID, MCU evidence) and 'web' (generic learning).
   Set window.TSID_OPTS = { lang, mode } before loading; each page then calls TSID.start(TSID_M). */
{
const T = window.THREE, OPTS = window.TSID_OPTS || {}, LANG = OPTS.lang === 'zh' ? 'zh' : 'en', MODE = OPTS.mode === 'web' ? 'web' : 'thesis';
const FS = 50, DT = 1 / FS, NS = 3000, NCH = 5, SEG = 512, HOP = 256, NFFT = 2048, NB = NFFT / 2 + 1, DF = FS / NFFT;
/* thesis: the four consensus frequencies of the five-channel record; web: uniform 5-storey shear frame, f1 = 3 Hz */
const TRUE = MODE === 'web'
  ? [1, 2, 3, 4].map((k, i) => ({ f: 3 * Math.sin((2 * k - 1) * Math.PI / 22) / Math.sin(Math.PI / 22), z: [.020, .015, .012, .010][i] }))
  : [{ f: 3.137, z: .020 }, { f: 9.482, z: .015 }, { f: 14.442, z: .012 }, { f: 17.751, z: .010 }];
const PHI = TRUE.map((m, k) => { const v = []; for (let j = 0; j < NCH; j++) v.push(Math.sin((2 * k + 1) * Math.PI * (j + 1) / (2 * NCH + 1))); const mx = Math.max(...v.map(Math.abs)); return v.map(x => x / mx); });
const LINKS = {
  zh: { pp: 'https://claude.ai/artifact/NkwkVedHoqdrm4z8YRDe11', fdd: 'https://claude.ai/artifact/SMPi12JnkbCM3tSUHVGEa9', efdd: 'https://claude.ai/artifact/CTJnmwcX26CQavZBot92t4', itd: 'https://claude.ai/artifact/ShsSyxGGamMhC3x8d7kpEC', era: 'https://claude.ai/artifact/NzebKBVqpQZguXpaB1oDys', ssi: 'https://claude.ai/artifact/GPX62sgyVhEEHMxxAAuWn3' },
  en: { pp: 'https://claude.ai/artifact/18P2msdsouTkKVGL9uyeWt', fdd: 'https://claude.ai/artifact/W5mfDfMwMRbpRqVkt2wKYU', efdd: 'https://claude.ai/artifact/PmyBnu1gQyoPuSvof72sGG', itd: 'https://claude.ai/artifact/XHR17oQYGvmfWrUJJv1iMe', era: 'https://claude.ai/artifact/9ofqzvENr6ZephdqAvCJX2', ssi: 'https://claude.ai/artifact/FLnmjguK2S1X4Zw852akQZ' }
};
const METHODS = [['pp', 'PP'], ['fdd', 'FDD'], ['efdd', 'EFDD'], ['itd', 'ITD'], ['era', 'ERA'], ['ssi', 'SSI']];
const BENCH = [['PP', 244.725, 61460], ['FDD', 310.747, 405564], ['EFDD', 328.141, 405564], ['ITD', 498.225, 405564], ['ERA', 2075.944, 48120], ['ERA-PW', 2121.080, 14144], ['SSI', 5583.462, 81932], ['SSI-PW', 3378.464, 14228]];
const PAIRS = []; for (let a = 0; a < NCH; a++) for (let b = a + 1; b < NCH; b++) PAIRS.push([a, b]);
const t = (zh, en) => ({ zh, en });
const S = {
  ch: t('测点 ', 'Sensor '), time: t('时间 0 → 60 s，50 Hz', 'Time 0 → 60 s, 50 Hz'), win: t('窗口滑动：512 点 Hann，重叠 50%', 'Sliding window: 512-point Hann, 50% overlap'),
  hann: t('Hann 窗 w[n]', 'Hann window w[n]'), seg1: t('第 1 段', 'Segment 1'), seg10: t('第 10 段', 'Segment 10'), segn: t('n = 0 … 511（10.24 s）', 'n = 0 … 511 (10.24 s)'),
  kept: t('（保留）', ' (kept)'), keepn: t('保留 n = ', 'Kept n = '), svx: t('奇异值序号（对数纵轴）', 'Singular value index (log axis)'), thr: t('阈值', 'Threshold'),
  stem: t('柱高 ∝ 1 − |λ|（越高阻尼越大）', 'Stem height ∝ 1 − |λ| (taller = more damping)'), lag: t('时滞 τ', 'Lag τ'), lnx: t('时间 t / s，纵轴 ln|r(t)|', 'Time t / s, vertical ln|r(t)|'),
  iter: t('迭代 t = ', 'Iteration t = '), overview: t('全流程总览', 'Pipeline overview'), mcu: t('MCU 实现', 'On the MCU'), err: t('三维视图无法初始化：', '3D view could not start: '),
  mode: t('模态 ', 'Mode '), miss: t('未检出', 'not found'), truef: t('真值 f (Hz)', 'True f (Hz)'), idf: t('识别 f (Hz)', 'Identified f (Hz)'), dev: t('偏差', 'Error'), truez: t('真值 ζ', 'True ζ'), idz: t('识别 ζ', 'Identified ζ'),
  other: t('其余候选：', 'Other candidates: '), resT: t('浏览器实时运行结果与合成真值对照', 'Live results against the synthetic ground truth'), flow: t('数据流转', 'Data flow'),
  benchT: t('ESP32-S3 板上实测（论文第 3 章）', 'Measured on the ESP32-S3 (thesis, Chapter 3)'), benchTime: t('60 s 回放时间', 'Runtime for a 60-s replay'), benchMem: t('采样增量峰值内存', 'Sampled incremental peak memory'),
  glanceT: t('六种方法一览', 'The six methods at a glance'),
  lang: t('English', '中文')
};
const GLANCE = {
  head: t(['方法', '域', '输出', '核心运算', '需定阶'], ['Method', 'Domain', 'Output', 'Core operation', 'Model order']),
  rows: [
    ['PP', t('频域', 'Frequency'), 'f', t('平均自谱，按突出度取峰', 'Averaged autospectrum, prominence peaks'), t('否', 'No')],
    ['FDD', t('频域', 'Frequency'), 'f, φ', t('逐谱线互谱矩阵 SVD', 'SVD of the CPSD matrix per line'), t('否', 'No')],
    ['EFDD', t('频域', 'Frequency'), 'f, φ, ζ', t('FDD + 钟形带 IFFT + 对数衰减', 'FDD + bell IFFT + log decrement'), t('否', 'No')],
    ['ITD', t('时域', 'Time'), 'f, ζ, φ', t('相关函数错位矩阵最小二乘', 'Least squares on shifted correlations'), t('是', 'Yes')],
    ['ERA', t('时域', 'Time'), 'f, φ, ζ', t('Hankel SVD + 平衡实现', 'Hankel SVD + balanced realization'), t('是', 'Yes')],
    ['SSI', t('时域', 'Time'), 'f, φ, ζ', t('Toeplitz SVD + 可观矩阵移位', 'Toeplitz SVD + observability shift'), t('是', 'Yes')]
  ]
};
let D = null;
const L = k => S[k][LANG];
function tr(v) { if (v == null) return v; if (typeof v === 'function') v = v(D); if (v && typeof v === 'object' && !Array.isArray(v) && ('zh' in v || 'en' in v)) return v[LANG] ?? v.zh; return v; }

/* ---------------- numerics ---------------- */
function rng(seed) { let s = seed >>> 0; return () => { s = (s + 0x6D2B79F5) >>> 0; let q = s; q = Math.imul(q ^ q >>> 15, q | 1); q ^= q + Math.imul(q ^ q >>> 7, q | 61); return ((q ^ q >>> 14) >>> 0) / 4294967296; }; }
function gauss(r) { let u = 0; while (u === 0) u = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); }
function synth() {
  const r = rng(20261205), Y = []; for (let c = 0; c < NCH; c++) Y.push(new Float64Array(NS));
  const gain = [1, .75, .55, .45];
  TRUE.forEach((m, k) => {
    const w = 2 * Math.PI * m.f, rr = Math.exp(-m.z * w * DT), th = w * DT * Math.sqrt(1 - m.z * m.z), a1 = 2 * rr * Math.cos(th), a2 = -rr * rr;
    let q1 = 0, q2 = 0; const q = new Float64Array(NS);
    for (let n = -800; n < NS; n++) { const q0 = a1 * q1 + a2 * q2 + gauss(r); q2 = q1; q1 = q0; if (n >= 0) q[n] = q0; }
    let sd = 0; for (const x of q) sd += x * x; sd = Math.sqrt(sd / NS);
    for (let c = 0; c < NCH; c++) { const g = gain[k] * PHI[k][c] / sd; for (let n = 0; n < NS; n++) Y[c][n] += g * q[n]; }
  });
  for (let c = 0; c < NCH; c++) { let mu = 0; for (let n = 0; n < NS; n++) { Y[c][n] += .12 * gauss(r); mu += Y[c][n]; } mu /= NS; for (let n = 0; n < NS; n++) Y[c][n] -= mu; }
  return Y;
}
function fft(re, im, inv) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) { let b = n >> 1; for (; j & b; b >>= 1) j ^= b; j ^= b; if (i < j) { let q = re[i]; re[i] = re[j]; re[j] = q; q = im[i]; im[i] = im[j]; im[j] = q; } }
  for (let len = 2; len <= n; len <<= 1) {
    const a = (inv ? 2 : -2) * Math.PI / len, wr = Math.cos(a), wi = Math.sin(a), h = len >> 1;
    for (let i = 0; i < n; i += len) { let cr = 1, ci = 0; for (let k = 0; k < h; k++) { const p = i + k, q = p + h, vr = re[q] * cr - im[q] * ci, vi = re[q] * ci + im[q] * cr; re[q] = re[p] - vr; im[q] = im[p] - vi; re[p] += vr; im[p] += vi; const z = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = z; } }
  }
  if (inv) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
}
function hann() { const w = new Float64Array(SEG); for (let i = 0; i < SEG; i++) w[i] = .5 - .5 * Math.cos(2 * Math.PI * i / (SEG - 1)); return w; }
function cpsd(Y) {
  const nseg = Math.floor((NS - SEG) / HOP) + 1, w = hann(); let U = 0; for (const x of w) U += x * x;
  const Gr = new Float64Array(NB * 25), Gi = new Float64Array(NB * 25);
  for (let s = 0; s < nseg; s++) {
    const X = Y.map(y => { const re = new Float64Array(NFFT), im = new Float64Array(NFFT); let mu = 0; for (let i = 0; i < SEG; i++) mu += y[s * HOP + i]; mu /= SEG; for (let i = 0; i < SEG; i++) re[i] = (y[s * HOP + i] - mu) * w[i]; fft(re, im); return [re, im]; });
    for (let k = 0; k < NB; k++) for (let i = 0; i < NCH; i++) for (let j = 0; j < NCH; j++) { const ar = X[i][0][k], ai = X[i][1][k], br = X[j][0][k], bi = X[j][1][k], q = k * 25 + i * 5 + j; Gr[q] += ar * br + ai * bi; Gi[q] += ai * br - ar * bi; }
  }
  const sc = 1 / (FS * U * nseg); for (let i = 0; i < Gr.length; i++) { Gr[i] *= sc; Gi[i] *= sc; }
  return { Gr, Gi, nseg, w };
}
function powIt(gr, gi, iters, v0, hist) {
  let vr = v0 ? v0.slice() : [1, .8, .6, .4, .2], vi = [0, 0, 0, 0, 0], s = 0;
  { const n = Math.hypot(...vr); vr = vr.map(x => x / n); }
  if (hist) hist.push(vr.map(Math.abs));
  for (let it = 0; it < iters; it++) {
    const wr = [], wi = [];
    for (let i = 0; i < 5; i++) { let a = 0, b = 0; for (let j = 0; j < 5; j++) { const r = gr[i * 5 + j], m = gi[i * 5 + j]; a += r * vr[j] - m * vi[j]; b += r * vi[j] + m * vr[j]; } wr.push(a); wi.push(b); }
    let n = 0; for (let i = 0; i < 5; i++) n += wr[i] * wr[i] + wi[i] * wi[i]; n = Math.sqrt(n) || 1e-300; s = n;
    vr = wr.map(x => x / n); vi = wi.map(x => x / n);
    if (hist) hist.push(vr.map((x, i) => Math.hypot(x, vi[i])));
  }
  return { s, vr, vi };
}
function runFDD(cp) {
  const s1 = new Float64Array(NB), s2 = new Float64Array(NB), U = [];
  for (let k = 0; k < NB; k++) {
    const gr = Array.from(cp.Gr.subarray(k * 25, k * 25 + 25)), gi = Array.from(cp.Gi.subarray(k * 25, k * 25 + 25));
    const a = powIt(gr, gi, 40); s1[k] = a.s; U.push({ r: a.vr, i: a.vi });
    for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) { gr[i * 5 + j] -= a.s * (a.vr[i] * a.vr[j] + a.vi[i] * a.vi[j]); gi[i * 5 + j] -= a.s * (a.vi[i] * a.vr[j] - a.vr[i] * a.vi[j]); }
    s2[k] = powIt(gr, gi, 25).s;
  }
  const db = Array.from(s1, x => 10 * Math.log10(x)), pk = peaks(db, 4);
  const modes = pk.map(p => ({ f: p.f, k: p.k, phi: realify(U[p.k].r.map((r, i) => C(r, U[p.k].i[i]))) }));
  return { s1, s2, U, pk, modes };
}
function peaks(arr, n, fmin = 1, fmax = 24) {
  const len = arr.length, out = [], k0 = Math.ceil(fmin / DF), k1 = Math.min(len - 2, Math.floor(fmax / DF));
  for (let k = k0; k <= k1; k++) if (arr[k] > arr[k - 1] && arr[k] >= arr[k + 1]) {
    let lm = arr[k], i = k; while (i > 0 && arr[i - 1] <= arr[k]) { i--; lm = Math.min(lm, arr[i]); }
    let rm = arr[k]; i = k; while (i < len - 1 && arr[i + 1] <= arr[k]) { i++; rm = Math.min(rm, arr[i]); }
    out.push({ k, f: k * DF, v: arr[k], p: arr[k] - Math.max(lm, rm) });
  }
  out.sort((a, b) => b.p - a.p); return out.slice(0, n).sort((a, b) => a.k - b.k);
}
function xcorr(a, b, m) { const r = new Float64Array(m + 1); for (let l = 0; l <= m; l++) { let s = 0; for (let n = 0; n < NS - l; n++) s += a[n] * b[n + l]; r[l] = s / NS; } return r; }
const zeros = (r, c) => Array.from({ length: r }, () => new Array(c).fill(0));
const tp = A => A[0].map((_, j) => A.map(r => r[j]));
function mul(A, B) { const r = A.length, k = B.length, c = B[0].length, M = zeros(r, c); for (let i = 0; i < r; i++) { const Ai = A[i], Mi = M[i]; for (let p = 0; p < k; p++) { const a = Ai[p]; if (a === 0) continue; const Bp = B[p]; for (let j = 0; j < c; j++) Mi[j] += a * Bp[j]; } } return M; }
function inv(A) {
  const n = A.length, M = A.map((r, i) => r.concat(Array.from({ length: n }, (_, j) => +(i === j))));
  for (let k = 0; k < n; k++) { let p = k; for (let i = k + 1; i < n; i++) if (Math.abs(M[i][k]) > Math.abs(M[p][k])) p = i; [M[k], M[p]] = [M[p], M[k]]; const d = M[k][k]; for (let j = 0; j < 2 * n; j++) M[k][j] /= d; for (let i = 0; i < n; i++) if (i !== k) { const f = M[i][k]; if (f) for (let j = 0; j < 2 * n; j++) M[i][j] -= f * M[k][j]; } }
  return M.map(r => r.slice(n));
}
function svd(A) { /* one-sided Jacobi, m >= n */
  const m = A.length, n = A[0].length, U = A.map(r => r.slice()), V = zeros(n, n); for (let i = 0; i < n; i++) V[i][i] = 1;
  for (let sw = 0; sw < 60; sw++) {
    let off = 0;
    for (let p = 0; p < n - 1; p++) for (let q = p + 1; q < n; q++) {
      let a = 0, b = 0, g = 0; for (let i = 0; i < m; i++) { const x = U[i][p], y = U[i][q]; a += x * x; b += y * y; g += x * y; }
      if (g === 0 || Math.abs(g) <= 1e-15 * Math.sqrt(a * b)) continue;
      off = Math.max(off, Math.abs(g) / Math.sqrt(a * b));
      const z = (b - a) / (2 * g), tn = (z >= 0 ? 1 : -1) / (Math.abs(z) + Math.sqrt(1 + z * z)), c = 1 / Math.sqrt(1 + tn * tn), s = c * tn;
      for (let i = 0; i < m; i++) { const x = U[i][p], y = U[i][q]; U[i][p] = c * x - s * y; U[i][q] = s * x + c * y; }
      for (let i = 0; i < n; i++) { const x = V[i][p], y = V[i][q]; V[i][p] = c * x - s * y; V[i][q] = s * x + c * y; }
    }
    if (off < 1e-12) break;
  }
  const Sv = []; for (let j = 0; j < n; j++) { let s = 0; for (let i = 0; i < m; i++) s += U[i][j] ** 2; Sv.push(Math.sqrt(s)); }
  const o = Sv.map((_, j) => j).sort((a, b) => Sv[b] - Sv[a]);
  return { S: o.map(j => Sv[j]), U: U.map(r => o.map(j => Sv[j] > 0 ? r[j] / Sv[j] : 0)), V: V.map(r => o.map(j => r[j])) };
}
const C = (r, i = 0) => ({ r, i }), cm = (a, b) => C(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r), cs = (a, b) => C(a.r - b.r, a.i - b.i), ca = (a, b) => C(a.r + b.r, a.i + b.i);
const cd = (a, b) => { const d = b.r * b.r + b.i * b.i; return C((a.r * b.r + a.i * b.i) / d, (a.i * b.r - a.r * b.i) / d); }, cab = a => Math.hypot(a.r, a.i);
function charpoly(A) { const n = A.length; let M = zeros(n, n); const c = [1]; for (let k = 1; k <= n; k++) { const Mk = mul(A, M); for (let i = 0; i < n; i++) Mk[i][i] += c[k - 1]; M = Mk; const AM = mul(A, M); let s = 0; for (let i = 0; i < n; i++) s += AM[i][i]; c.push(-s / k); } return c; }
function csolve(A, mu, b) {
  const n = A.length, M = A.map((r, i) => r.map((v, j) => i === j ? cs(C(v), mu) : C(v))), y = b.map(v => C(v.r, v.i));
  for (let k = 0; k < n; k++) { let p = k; for (let i = k + 1; i < n; i++) if (cab(M[i][k]) > cab(M[p][k])) p = i; [M[k], M[p]] = [M[p], M[k]]; [y[k], y[p]] = [y[p], y[k]]; if (cab(M[k][k]) < 1e-280) M[k][k] = C(1e-280); for (let i = k + 1; i < n; i++) { const f = cd(M[i][k], M[k][k]); for (let j = k; j < n; j++) M[i][j] = cs(M[i][j], cm(f, M[k][j])); y[i] = cs(y[i], cm(f, y[k])); } }
  const x = new Array(n); for (let i = n - 1; i >= 0; i--) { let s = y[i]; for (let j = i + 1; j < n; j++) s = cs(s, cm(M[i][j], x[j])); x[i] = cd(s, M[i][i]); } return x;
}
function eig(A) { /* eigenvalues by characteristic polynomial + Durand-Kerner; vectors by inverse iteration */
  const n = A.length, c = charpoly(A), z = []; let w = C(1); for (let k = 0; k < n; k++) { z.push(w); w = cm(w, C(.4, .9)); }
  const pe = x => { let p = C(1); for (let k = 1; k <= n; k++) p = ca(cm(p, x), C(c[k])); return p; };
  for (let it = 0; it < 2000; it++) { let mx = 0; for (let k = 0; k < n; k++) { let d = C(1); for (let j = 0; j < n; j++) if (j !== k) d = cm(d, cs(z[k], z[j])); const dz = cd(pe(z[k]), d); z[k] = cs(z[k], dz); mx = Math.max(mx, cab(dz)); } if (mx < 1e-15) break; }
  return z.map(l => { if (Math.abs(l.i) < 1e-12) l = C(l.r); const mu = C(l.r * (1 + 1e-10) + 1e-13, l.i * (1 + 1e-10)); let x = Array.from({ length: n }, (_, i) => C(1, .1 * i)); for (let it = 0; it < 3; it++) { x = csolve(A, mu, x); const nr = Math.sqrt(x.reduce((s, v) => s + v.r * v.r + v.i * v.i, 0)) || 1; x = x.map(v => C(v.r / nr, v.i / nr)); } return { l, v: x }; });
}
function realify(z) { let k = 0; z.forEach((v, i) => { if (cab(v) > cab(z[k])) k = i; }); const ph = Math.atan2(z[k].i, z[k].r), r = z.map(v => v.r * Math.cos(ph) + v.i * Math.sin(ph)); const m = Math.max(...r.map(Math.abs)) || 1; let o = r.map(x => x / m); if (o[NCH - 1] < 0 && o.length === NCH) o = o.map(x => -x); return o; }
const mac = (a, b) => { let ab = 0, aa = 0, bb = 0; a.forEach((x, i) => { ab += x * b[i]; aa += x * x; bb += b[i] * b[i]; }); return ab * ab / (aa * bb); };
function cmac(u, v) { let re = 0, im = 0, uu = 0, vv = 0; for (let i = 0; i < u.r.length; i++) { re += u.r[i] * v.r[i] + u.i[i] * v.i[i]; im += u.r[i] * v.i[i] - u.i[i] * v.r[i]; uu += u.r[i] ** 2 + u.i[i] ** 2; vv += v.r[i] ** 2 + v.i[i] ** 2; } return (re * re + im * im) / (uu * vv); }
function modal(A, Cm) {
  return eig(A).map(e => {
    const lr = Math.log(cab(e.l)), li = Math.atan2(e.l.i, e.l.r), w = Math.hypot(lr, li) / DT;
    const f = w / (2 * Math.PI), z = -lr / Math.hypot(lr, li);
    const phi = Cm ? realify(Cm.map(row => row.reduce((s, c, j) => ca(s, cm(C(c), e.v[j])), C(0)))) : null;
    return { l: e.l, f, z, phi, ok: e.l.i > 1e-9 && f > .5 && f < 24.5 && z > 0 && z < .1 };
  });
}
function order(Sv, cap) { let n = Sv.filter(s => s > .002 * Sv[0]).length; n -= n % 2; return Math.max(2, Math.min(n, cap, Sv.length)); }
function era(Y, chs, p, q, cap) {
  const m = chs.length, Lm = p + q, R = [];
  for (let l = 0; l <= Lm; l++) R.push(zeros(m, m));
  for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { const r = xcorr(Y[chs[j]], Y[chs[i]], Lm); for (let l = 0; l <= Lm; l++) R[l][i][j] = r[l]; }
  const H = sh => { const M = []; for (let a = 0; a < p; a++) for (let i = 0; i < m; i++) { const row = []; for (let b = 0; b < q; b++) for (let j = 0; j < m; j++) row.push(R[a + b + sh][i][j]); M.push(row); } return M; };
  const H0 = H(1), H1 = H(2), sv = svd(H0), n = order(sv.S, cap);
  const Un = sv.U.map(r => r.slice(0, n)), Vn = sv.V.map(r => r.slice(0, n)), sh = sv.S.slice(0, n).map(Math.sqrt);
  const A = mul(mul(tp(Un), H1), Vn); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) A[i][j] /= sh[i] * sh[j];
  const Cm = Un.slice(0, m).map(r => r.map((x, j) => x * sh[j]));
  return { R, H0, H1, sv, n, A, C: Cm, poles: modal(A, m === NCH ? Cm : null) };
}
function ssi(Y, chs, i, cap) {
  const m = chs.length, Lm = [];
  for (let l = 0; l < 2 * i; l++) Lm.push(zeros(m, m));
  for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) { const r = xcorr(Y[chs[b]], Y[chs[a]], 2 * i - 1); for (let l = 0; l < 2 * i; l++) Lm[l][a][b] = r[l]; }
  const Tm = []; for (let r = 0; r < i; r++) for (let a = 0; a < m; a++) { const row = []; for (let s = 0; s < i; s++) for (let b = 0; b < m; b++) row.push(Lm[i + r - s][a][b]); Tm.push(row); }
  const sv = svd(Tm), n = order(sv.S, cap), sh = sv.S.slice(0, n).map(Math.sqrt);
  const O = sv.U.map(r => r.slice(0, n).map((x, j) => x * sh[j])), Ou = O.slice(0, m * (i - 1)), Od = O.slice(m);
  const A = mul(inv(mul(tp(Ou), Ou)), mul(tp(Ou), Od)), Cm = O.slice(0, m);
  return { L: Lm, T: Tm, sv, n, O, Ou, Od, A, C: Cm, poles: modal(A, m === NCH ? Cm : null) };
}
function cluster(fs, tol = .07, minv = 3) {
  const s = fs.slice().sort((a, b) => a - b), used = s.map(() => false), out = [];
  for (let i = 0; i < s.length; i++) {
    if (used[i]) continue; const f0 = s[i], w = tol * Math.max(f0, 1), mem = [];
    for (let j = i; j < s.length; j++) if (!used[j] && s[j] - f0 <= w) mem.push(j);
    if (mem.length >= minv) { mem.forEach(j => used[j] = true); const v = mem.map(j => s[j]); out.push({ f0, f1: v[v.length - 1], f: v.reduce((a, b) => a + b, 0) / v.length, n: v.length }); }
  }
  return out;
}
function pairwise(fn) { const cands = []; const runs = PAIRS.map(([a, b], row) => { const r = fn([a, b]); r.poles.filter(p => p.ok).forEach(p => cands.push({ f: p.f, row })); return r; }); return { runs, cands, clusters: cluster(cands.map(c => c.f)) }; }
function itd(Y) {
  const runs = [], cands = [];
  PAIRS.forEach(([a, b], row) => {
    const R = xcorr(Y[a], Y[b], 100), M1 = [], M2 = [];
    for (let k = 0; k < 4; k++) { M1.push([]); M2.push([]); for (let c = 0; c < 97; c++) { M1[k].push(R[k + c]); M2[k].push(R[k + c + 1]); } }
    const G = mul(M1, tp(M1)); let s = 0; for (let k = 0; k < 4; k++) s += G[k][k]; for (let k = 0; k < 4; k++) G[k][k] += 1e-6 * s / 4;
    const A = mul(mul(M2, tp(M1)), inv(G)), ev = eig(A);
    ev.forEach(e => { const f = Math.abs(Math.atan2(e.l.i, e.l.r)) / (2 * Math.PI * DT); if (f > .5 && f < 24.5 && Math.abs(e.l.i) > 1e-9) cands.push({ f, row }); });
    runs.push({ a, b, R, M1, M2, A, ev });
  });
  return { runs, cands, clusters: cluster(cands.map(c => c.f)) };
}
function efdd(F) {
  return F.pk.map(p => {
    const k0 = p.k, u0 = F.U[k0]; let a = k0, b = k0;
    while (a > 1 && k0 - a < 60 && cmac(F.U[a - 1], u0) > .8) a--;
    while (b < NB - 2 && b - k0 < 60 && cmac(F.U[b + 1], u0) > .8) b++;
    const re = new Float64Array(NFFT), im = new Float64Array(NFFT);
    for (let k = a; k <= b; k++) { re[k] = F.s1[k]; if (k > 0) re[NFFT - k] = F.s1[k]; }
    fft(re, im, true); const r0 = re[0], r = Array.from(re.subarray(0, 400), x => x / r0);
    const ext = []; for (let n = 1; n < 399; n++) { const v = Math.abs(r[n]); if (v > Math.abs(r[n - 1]) && v >= Math.abs(r[n + 1])) { if (v < .15) break; if (v <= .95) ext.push(n); } }
    const tt = ext.map(n => n * DT), y = ext.map(n => Math.log(Math.abs(r[n]))), N = tt.length;
    const mt = tt.reduce((s, x) => s + x, 0) / N, my = y.reduce((s, x) => s + x, 0) / N;
    let sxy = 0, sxx = 0; tt.forEach((x, i) => { sxy += (x - mt) * (y[i] - my); sxx += (x - mt) ** 2; });
    const slope = sxy / sxx, icpt = my - slope * mt;
    const zc = []; for (let n = 1; n <= ext[N - 1]; n++) if (r[n - 1] * r[n] < 0) zc.push(n - 1 + r[n - 1] / (r[n - 1] - r[n]));
    const fd = zc.length > 1 ? (zc.length - 1) / (2 * (zc[zc.length - 1] - zc[0]) * DT) : p.f;
    const sig = -slope, wd = 2 * Math.PI * fd, z = sig / Math.hypot(sig, wd), fn = fd / Math.sqrt(1 - z * z);
    return { k0, a, b, r, ext, t: tt, y, slope, icpt, fd, f: fn, z, phi: realify(u0.r.map((x, i) => C(x, u0.i[i]))) };
  });
}
function makeData() {
  const Y = synth(), d = { Y }; let cp, fd;
  d.cpsd = () => cp || (cp = cpsd(Y));
  d.fdd = () => fd || (fd = runFDD(d.cpsd()));
  d.gabs = k => { const g = d.cpsd(), M = zeros(5, 5); for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) M[i][j] = Math.hypot(g.Gr[k * 25 + i * 5 + j], g.Gi[k * 25 + i * 5 + j]); return M; };
  d.cube = (step = 8) => { const out = []; for (let k = 0; k < NB; k += step) out.push(d.gabs(k)); return out; };
  return d;
}

/* ---------------- 3D builders ---------------- */
const COL = { sky: 0x8fd3ff, pink: 0xff5c8a, white: 0xffffff, plate: 0x0d3156, grid: 0x1f5788, deep: 0x071a2e };
const cLo = new T.Color(0x1d4f80), cSky = new T.Color(COL.sky), cW = new T.Color(0xffffff), cPk = new T.Color(COL.pink), cPkLo = new T.Color(0x6a2850), cBg = new T.Color(COL.deep);
function ramp(a, neg) { a = Math.max(0, Math.min(1, a)); const c = new T.Color(); if (neg) return c.copy(cPkLo).lerp(cPk, Math.min(1, a * 1.25)); return a < .7 ? c.copy(cLo).lerp(cSky, a / .7) : c.copy(cSky).lerp(cW, (a - .7) / .3); }
const sMat = (color, op = 1) => new T.MeshStandardMaterial({ color, transparent: true, opacity: op, roughness: .5, metalness: .05 });
const bMat = (color, op = 1) => new T.MeshBasicMaterial({ color, transparent: true, opacity: op, depthWrite: false, side: T.DoubleSide });
const lMat = (color, op = 1) => new T.LineBasicMaterial({ color, transparent: true, opacity: op });
const V3 = (x, y, z) => new T.Vector3(x, y, z);
const poly = (pts, color, op = 1) => new T.Line(new T.BufferGeometry().setFromPoints(pts.map(p => V3(p[0], p[1], p[2]))), lMat(color, op));
const setA = (o, a) => { o.material.userData.base = a; };
const sci = v => { const a = Math.abs(v); return a !== 0 && (a < 1e-3 || a >= 1e4) ? v.toExponential(3) : v.toFixed(4); };
const fx = f => -5 + 10 * f / 25;
function inst(n, op = .95, centred) { const g = new T.BoxGeometry(1, 1, 1); if (!centred) g.translate(0, .5, 0); const m = new T.InstancedMesh(g, sMat(0xffffff, op), n); m.frustumCulled = false; return m; }
function curtain(xs, ys, z, y0, color, op = .3) {
  const n = xs.length, pos = new Float32Array(n * 6), col = new Float32Array(n * 6), idx = [], c = new T.Color(color);
  for (let i = 0; i < n; i++) { pos.set([xs[i], ys[i], z, xs[i], y0, z], i * 6); col.set([c.r, c.g, c.b, cBg.r, cBg.g, cBg.b], i * 6); if (i < n - 1) { const a = 2 * i; idx.push(a, a + 1, a + 2, a + 1, a + 3, a + 2); } }
  const g = new T.BufferGeometry(); g.setAttribute('position', new T.BufferAttribute(pos, 3)); g.setAttribute('color', new T.BufferAttribute(col, 3)); g.setIndex(idx);
  const mesh = new T.Mesh(g, new T.MeshBasicMaterial({ vertexColors: true, transparent: true, opacity: op, side: T.DoubleSide, depthWrite: false }));
  const ln = poly(xs.map((x, i) => [x, ys[i], z]), color, .95), grp = new T.Group(); grp.add(mesh, ln); return { grp, mesh, ln };
}
function plate(w = 11, d = 9) {
  const g = new T.Group(), b = new T.Mesh(new T.BoxGeometry(w, .14, d), sMat(COL.plate, .92)); b.position.y = -.08; g.add(b);
  const e = new T.LineSegments(new T.EdgesGeometry(new T.BoxGeometry(w, .14, d)), lMat(COL.sky, .45)); e.position.y = -.08; g.add(e);
  const pts = []; for (let x = -w / 2 + 1; x < w / 2; x += 1) pts.push(V3(x, .002, -d / 2), V3(x, .002, d / 2)); for (let z = -d / 2 + 1; z < d / 2; z += 1) pts.push(V3(-w / 2, .002, z), V3(w / 2, .002, z));
  g.add(new T.LineSegments(new T.BufferGeometry().setFromPoints(pts), lMat(COL.grid, .45))); return g;
}
const V = {};
V.comp = (...items) => { const g = new T.Group(), parts = [], ticks = []; items.forEach(([it, x = 0, y = 0, z = 0, s = 1]) => { it.g.position.set(x, y, z); it.g.scale.setScalar(s); g.add(it.g); (it.parts || []).forEach(p => parts.push([p[0] * s + x, p[1] * s + y, p[2] * s + z, p[3]])); if (it.tick) ticks.push(it.tick); }); return { g, parts, tick: q => ticks.forEach(f => f(q)) }; };
V.signals = (Y, o = {}) => {
  const g = new T.Group(), parts = [], n = Y[0].length, ds = o.ds || 4, Lx = 10, Dz = 7; let mx = 0; Y.forEach(y => y.forEach(v => { mx = Math.max(mx, Math.abs(v)); }));
  Y.forEach((y, c) => { const xs = [], ys = []; for (let q = 0; q < n; q += ds) { xs.push(-Lx / 2 + Lx * q / (n - 1)); ys.push(1.5 + y[q] / mx * 1.2); } const z = -Dz / 2 + Dz * c / (Y.length - 1); g.add(curtain(xs, ys, z, 1.5, COL.sky, .16).grp); parts.push([-Lx / 2 - .2, 1.6, z, L('ch') + (c + 1)]); });
  parts.push([0, .1, Dz / 2 + .7, L('time')]);
  let tick = null;
  if (o.win) { const bx = o.win.map(([s, len]) => { const x0 = -Lx / 2 + Lx * s / (n - 1), w = Lx * len / (n - 1), m = new T.Mesh(new T.BoxGeometry(w, 3, Dz + .8), bMat(COL.pink, .03)); m.position.set(x0 + w / 2, 1.5, 0); g.add(m); return m; }); tick = q => { const k = Math.floor(q * 1.1) % bx.length; bx.forEach((b, i) => setA(b, i === k ? .2 : .025)); }; parts.push([0, 3.4, -Dz / 2, L('win')]); }
  return { g, parts, tick };
};
V.segments = (y) => {
  const g = new T.Group(), parts = [], w = hann(), nseg = Math.floor((NS - SEG) / HOP) + 1, rows = []; let mx = 0; for (const v of y) mx = Math.max(mx, Math.abs(v));
  for (let s = 0; s < nseg; s++) { const xs = [], ys = []; for (let i = 0; i < SEG; i += 2) { xs.push(-5 + 10 * i / (SEG - 1)); ys.push(1.3 + y[s * HOP + i] * w[i] / mx * 1.3); } const c = curtain(xs, ys, -3.4 + s * .76, 1.3, COL.sky, .14); g.add(c.grp); rows.push(c); }
  const hx = [], hy = []; for (let i = 0; i < SEG; i += 4) { hx.push(-5 + 10 * i / (SEG - 1)); hy.push(1.3 + w[i] * 1.6); } g.add(curtain(hx, hy, -4.1, 1.3, COL.pink, .22).grp);
  parts.push([0, 3.1, -4.1, L('hann')], [-5.3, 1.4, -3.4, L('seg1')], [-5.3, 1.4, -3.4 + 9 * .76, L('seg10')], [0, .1, 4.3, L('segn')]);
  return { g, parts, tick: q => { const k = Math.floor(q * 1.1) % rows.length; rows.forEach((r, i) => { setA(r.mesh, i === k ? .55 : .12); setA(r.ln, i === k ? 1 : .55); }); } };
};
V.spectra = (items, o = {}) => {
  const g = new T.Group(), parts = [], H = o.H || 3.6, rg = o.range || 50, step = o.step || 2, Dz = o.D ?? 6, bz = o.bz ?? Dz;
  let mx = -1e9; items.forEach(it => it.y.forEach(v => { mx = Math.max(mx, 10 * Math.log10(v)); }));
  const Yv = v => .25 + Math.max(0, (10 * Math.log10(v) - (mx - rg)) / rg) * H;
  items.forEach((it, n) => {
    const z = it.z ?? (items.length > 1 ? -Dz / 2 + Dz * n / (items.length - 1) : 0), xs = [], ys = [], k0 = it.k0 ?? 0, k1 = it.k1 ?? NB - 1;
    for (let k = k0; k <= k1; k += (it.k0 != null ? 1 : step)) { xs.push(fx(k * DF)); ys.push(Yv(it.y[k])); }
    const c = curtain(xs, ys, z, .25, it.color || COL.sky, it.op ?? .3); g.add(c.grp); if (it.label) parts.push([5.3, ys[ys.length - 1] + .2, z, it.label]);
  });
  (o.beams || []).forEach(b => { const m = new T.Mesh(new T.BoxGeometry(.06, H + .5, bz + .6), bMat(COL.pink, .32)); m.position.set(fx(b.f), .25 + (H + .5) / 2, 0); g.add(m); parts.push([fx(b.f), H + .95, 0, b.label]); });
  [0, 5, 10, 15, 20, 25].forEach(f => parts.push([fx(f), .05, bz / 2 + 1, f + (f === 25 ? ' Hz' : '')]));
  g.add(poly([[-5, .02, bz / 2 + .6], [5, .02, bz / 2 + .6]], COL.sky, .6));
  return { g, parts, Yv };
};
V.cube = (Sl, o = {}) => {
  const g = new T.Group(), ns = Sl.length, m = Sl[0].length, Lx = o.L || 10, sp = o.sp || .8, dx = Lx / ns, parts = []; let lo = 1e300, hi = -1e300;
  const val = v => o.log ? 10 * Math.log10(Math.abs(v) + 1e-30) : Math.abs(v);
  Sl.forEach(M => M.forEach(r => r.forEach(v => { const x = val(v); hi = Math.max(hi, x); lo = Math.min(lo, x); })));
  const norm = v => o.log ? Math.max(0, (val(v) - (hi - (o.range || 45))) / (o.range || 45)) : val(v) / hi;
  const im = inst(ns * m * m, .92, true), m4 = new T.Matrix4(); let k = 0;
  for (let s = 0; s < ns; s++) for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { const v = Sl[s][i][j], a = norm(v), z = (.14 + .86 * a) * sp * .82; m4.makeScale(Math.min(dx * .86, z), z, z); m4.setPosition(-Lx / 2 + dx * (s + .5), .6 + (m - 1 - i) * sp, (j - (m - 1) / 2) * sp); im.setMatrixAt(k, m4); im.setColorAt(k, ramp(a, o.signed && v < 0)); k++; }
  im.instanceColor.needsUpdate = true; g.add(im);
  im.userData.tip = id => { const s = Math.floor(id / (m * m)), i = Math.floor(id % (m * m) / m), j = id % m; return o.tip(s, i, j, Sl[s][i][j]); };
  parts.push([-Lx / 2 - .4, .6 + (m - 1) * sp + .5, 0, tr(o.yl) || 'i ↓'], [0, .1, (m - 1) * sp / 2 + 1, tr(o.xl) || 'f →'], [Lx / 2 + .5, .6, -(m - 1) * sp / 2, tr(o.zl) || 'j']);
  let tick = null;
  if (o.scan) { const pl = new T.Mesh(new T.PlaneGeometry(m * sp + .5, m * sp + .5), bMat(COL.pink, .2)); pl.rotation.y = Math.PI / 2; pl.position.set(-Lx / 2, .6 + (m - 1) * sp / 2, 0); g.add(pl); tick = q => { pl.position.x = -Lx / 2 + ((q * .07) % 1) * Lx; }; parts.push([0, .6 + m * sp + .3, 0, tr(o.scan)]); }
  return { g, parts, tick };
};
V.matrix = (M, o = {}) => {
  const g = new T.Group(), r = M.length, c = M[0].length, w = o.w || 9, d = o.d || 7, h = o.h ?? 2.4, cx = o.cx || Math.min(w / c, d / r), cz = o.cz || cx, gp = o.gap ?? .14, y0 = o.y || 0, parts = [];
  let mx = 0; M.forEach(R => R.forEach(v => { mx = Math.max(mx, Math.abs(v)); })); mx = mx || 1;
  const im = inst(r * c, o.op ?? .95), m4 = new T.Matrix4(), base = [], X = j => -c * cx / 2 + cx * (j + .5), Z = i => -r * cz / 2 + cz * (i + .5);
  for (let i = 0; i < r; i++) for (let j = 0; j < c; j++) { const v = M[i][j], a = Math.abs(v) / mx, k = i * c + j; m4.makeScale(cx * (1 - gp), Math.max(.025, (o.lin ? a : Math.sqrt(a)) * h), cz * (1 - gp)); m4.setPosition(X(j), y0, Z(i)); im.setMatrixAt(k, m4); const col = ramp(o.lin ? a : Math.sqrt(a), o.signed && v < 0); im.setColorAt(k, col); base.push(col); }
  im.instanceColor.needsUpdate = true; g.add(im);
  const nm = o.name || 'M'; im.userData.tip = k => `${nm}[${Math.floor(k / c) + 1}, ${k % c + 1}] = ${sci(M[Math.floor(k / c)][k % c])}`;
  const x0 = -c * cx / 2, x1 = c * cx / 2, z0 = -r * cz / 2, z1 = r * cz / 2, pts = [V3(x0, y0, z0), V3(x1, y0, z0), V3(x1, y0, z0), V3(x1, y0, z1), V3(x1, y0, z1), V3(x0, y0, z1), V3(x0, y0, z1), V3(x0, y0, z0)];
  if (o.block) { const [br, bc] = o.block; for (let i = br; i < r; i += br) pts.push(V3(x0, y0 + .005, z0 + i * cz), V3(x1, y0 + .005, z0 + i * cz)); for (let j = bc; j < c; j += bc) pts.push(V3(x0 + j * cx, y0 + .005, z0), V3(x0 + j * cx, y0 + .005, z1)); }
  g.add(new T.LineSegments(new T.BufferGeometry().setFromPoints(pts), lMat(o.edge || COL.sky, .55)));
  if (o.label) parts.push([0, y0 + (o.ly ?? .15), z0 - .3, tr(o.label)]);
  let tick = null;
  if (o.lag) {
    const lags = o.lags || [...new Set(Array.from({ length: r * c }, (_, k) => o.lag(Math.floor(k / c), k % c)))].sort((a, b) => a - b), hi = new T.Color(o.hi || 0xffffff); let cur = null;
    tick = q => { const lg = lags[Math.floor(q / (o.period || .75)) % lags.length]; if (lg === cur) return; cur = lg; for (let i = 0; i < r; i++) for (let j = 0; j < c; j++) { const k = i * c + j; im.setColorAt(k, o.lag(i, j) === lg ? hi : base[k]); } im.instanceColor.needsUpdate = true; };
    if (o.lagLabel) parts.push([0, y0 + .1, z1 + .75, () => cur == null ? '' : tr(o.lagLabel(cur))]);
  }
  return { g, parts, tick };
};
V.bars = (vals, o = {}) => {
  const g = new T.Group(), n = vals.length, w = o.w || 9, H = o.H || 4, bw = w / n, parts = [], pos = vals.filter(v => v > 0), lo = Math.log10(Math.min(...pos)), hi = Math.log10(Math.max(...pos)), Hy = v => .1 + Math.max(0, (Math.log10(Math.max(v, 1e-300)) - lo) / (hi - lo)) * H * .92;
  const im = inst(n, .95), m4 = new T.Matrix4();
  vals.forEach((v, k) => { m4.makeScale(bw * .72, Hy(v), 1); m4.setPosition(-w / 2 + bw * (k + .5), 0, 0); im.setMatrixAt(k, m4); im.setColorAt(k, k < o.keep ? cPk : ramp(.45)); });
  im.instanceColor.needsUpdate = true; g.add(im); im.userData.tip = k => `σ${k + 1} = ${sci(vals[k])}${k < o.keep ? L('kept') : ''}`;
  if (o.thr) { const y = Hy(o.thr), pl = new T.Mesh(new T.BoxGeometry(w + .6, .02, 1.8), bMat(COL.pink, .22)); pl.position.y = y; g.add(pl); g.add(poly([[-w / 2 - .3, y, .9], [w / 2 + .3, y, .9]], COL.pink, .9)); parts.push([w / 2 - .4, y + .15, .9, o.thrLabel || L('thr')]); }
  parts.push([-w / 2 + bw * .5, Hy(vals[0]) + .2, 0, 'σ₁'], [-w / 2 + bw * o.keep / 2, Hy(vals[o.keep - 1]) + .7, 0, L('keepn') + o.keep], [0, .05, 1.6, L('svx')]);
  return { g, parts };
};
V.zplane = (eigs, o = {}) => {
  const g = new T.Group(), R = o.R || 3.5, parts = [], disk = new T.Mesh(new T.CircleGeometry(R, 96), bMat(COL.sky, .06)); disk.rotation.x = -Math.PI / 2; disk.position.y = .01; g.add(disk);
  const ring = new T.Mesh(new T.RingGeometry(R - .03, R + .03, 160), bMat(COL.sky, .85)); ring.rotation.x = -Math.PI / 2; ring.position.y = .02; g.add(ring);
  g.add(poly([[-R - .7, .02, 0], [R + .7, .02, 0]], COL.sky, .45), poly([[0, .02, R + .7], [0, .02, -R - .7]], COL.sky, .45));
  parts.push([R + .9, .05, 0, 'Re'], [0, .05, -R - .9, 'Im']);
  [5, 10, 15, 20].forEach(f => { const th = 2 * Math.PI * f * DT; g.add(poly([[R * Math.cos(th), .02, -R * Math.sin(th)], [1.08 * R * Math.cos(th), .02, -1.08 * R * Math.sin(th)]], COL.sky, .8)); parts.push([1.17 * R * Math.cos(th), .05, -1.17 * R * Math.sin(th), f + ' Hz']); });
  const sg = new T.SphereGeometry(.12, 16, 12), pulse = [];
  eigs.forEach((e, k) => {
    const x = e.l.r * R, z = -e.l.i * R, h = Math.min(3, Math.max(0, 1 - cab(e.l)) * 90) + .15, ok = o.keep ? o.keep(e, k) : e.ok;
    g.add(poly([[x, .02, z], [x, h, z]], ok ? COL.pink : COL.sky, ok ? .8 : .35));
    const s = new T.Mesh(sg, sMat(ok ? COL.pink : COL.sky, ok ? 1 : .6)); s.position.set(x, h, z); if (!ok) s.scale.setScalar(.7); g.add(s); if (ok) pulse.push(s);
    if (ok && o.label !== false && e.l.i > 0) { const ang = Math.atan2(-z, x), lx = 1.55 * R * Math.cos(ang), lz = -1.55 * R * Math.sin(ang), ly = h + .3 + (k % 2) * .5; g.add(poly([[x, h, z], [lx, ly, lz]], COL.pink, .6)); parts.push([lx, ly + .1, lz, `${e.f.toFixed(2)} Hz  ζ ${(e.z * 100).toFixed(1)}%`]); }
  });
  parts.push([0, 3.4, R, L('stem')]);
  return { g, parts, tick: q => pulse.forEach((s, i) => s.scale.setScalar(1 + .18 * Math.sin(q * 3 + i))) };
};
V.building = (modes) => {
  const g = new T.Group(), n = modes.length, sp = Math.min(2.5, 10.4 / n), fw = Math.min(1.4, sp * .66), cw = fw * .47, parts = [], fl = [], lines = [], hgt = .72;
  modes.forEach((m, k) => {
    const x0 = (k - (n - 1) / 2) * sp, gr = new T.Mesh(new T.BoxGeometry(fw + .3, .1, fw + .3), sMat(COL.sky, .35)); gr.position.set(x0, .05, 0); g.add(gr);
    const fs = []; for (let j = 0; j < NCH; j++) { const f = new T.Mesh(new T.BoxGeometry(fw, .09, fw), sMat(COL.sky, .85)); f.position.set(x0, (j + 1) * hgt, 0); const s = new T.Mesh(new T.SphereGeometry(.09, 12, 10), sMat(COL.pink, 1)); s.position.y = .1; f.add(s); g.add(f); fs.push(f); }
    const geo = new T.BufferGeometry(); geo.setAttribute('position', new T.BufferAttribute(new Float32Array(NCH * 4 * 6), 3)); const ls = new T.LineSegments(geo, lMat(COL.white, .7)); g.add(ls);
    fl.push({ x0, fs, phi: m.phi }); lines.push(ls); parts.push([x0, NCH * hgt + .75, 0, m.label]);
  });
  const tick = q => { const s = Math.sin(2 * Math.PI * .5 * q); fl.forEach((b, k) => { const p = lines[k].geometry.attributes.position, a = p.array; let w = 0; for (let j = 0; j < NCH; j++) { const am = Math.min(.6, sp * .3), xb = j ? b.x0 + b.phi[j - 1] * am * s : b.x0, xt = b.x0 + b.phi[j] * am * s; b.fs[j].position.x = xt; for (const [cx, cz] of [[-cw, -cw], [cw, -cw], [cw, cw], [-cw, cw]]) { a[w++] = xb + cx; a[w++] = j * hgt + (j ? 0 : .1); a[w++] = cz; a[w++] = xt + cx; a[w++] = (j + 1) * hgt; a[w++] = cz; } } p.needsUpdate = true; }); };
  tick(.5); return { g, parts, tick };
};
V.decay = (rows, o = {}) => {
  const g = new T.Group(), parts = [], n = o.n || rows[0].y.length, Dz = o.D ?? 7, sg = new T.SphereGeometry(.07, 10, 8);
  rows.forEach((r, k) => {
    const z = rows.length > 1 ? -Dz / 2 + Dz * k / (rows.length - 1) : 0, xs = [], ys = []; let mx = 0; for (let i = 0; i < n; i++) mx = Math.max(mx, Math.abs(r.y[i]));
    for (let i = 0; i < n; i++) { xs.push(-5 + 10 * i / (n - 1)); ys.push(1.5 + r.y[i] / mx * 1.25); }
    g.add(curtain(xs, ys, z, 1.5, r.color || COL.sky, .2).grp); if (r.label) parts.push([-5.5, 1.6, z, r.label]);
    (r.ext || []).forEach(i => { const s = new T.Mesh(sg, sMat(COL.pink, 1)); s.position.set(xs[i], ys[i], z); g.add(s); });
    if (r.env) { const up = [], dn = []; for (let i = 0; i < n; i += 2) { const e = Math.exp(r.env.a + r.env.b * i * DT) / mx * 1.25; up.push([xs[i], 1.5 + e, z]); dn.push([xs[i], 1.5 - e, z]); } g.add(poly(up, COL.pink, .75), poly(dn, COL.pink, .75)); }
  });
  parts.push([0, .1, Dz / 2 + .8, tr(o.xl) || L('lag')]); return { g, parts };
};
V.lnfit = (sets) => {
  const g = new T.Group(), parts = [], sg = new T.SphereGeometry(.09, 12, 10); let lo = 1e9, hi = -1e9, tm = 0;
  sets.forEach(s => { s.y.forEach(v => { lo = Math.min(lo, v); hi = Math.max(hi, v); }); tm = Math.max(tm, s.t[s.t.length - 1]); });
  const X = q => -5 + 10 * q / tm, Yp = v => .3 + (v - lo) / (hi - lo) * 3.2;
  sets.forEach((s, k) => { const z = -3 + 6 * k / Math.max(1, sets.length - 1); s.t.forEach((q, i) => { const m = new T.Mesh(sg, sMat(COL.pink, 1)); m.position.set(X(q), Yp(s.y[i]), z); g.add(m); }); const t0 = s.t[0], t1 = s.t[s.t.length - 1]; g.add(poly([[X(t0), Yp(s.icpt + s.slope * t0), z], [X(t1), Yp(s.icpt + s.slope * t1), z]], COL.white, .9)); parts.push([X(t1) + .3, Yp(s.icpt + s.slope * t1) + .3, z, s.label]); g.add(poly([[-5, .02, z], [5, .02, z]], COL.sky, .3)); });
  parts.push([0, .1, 4, L('lnx')]); return { g, parts };
};
V.dots = (cands, clusters, o = {}) => {
  const g = new T.Group(), parts = [], R = o.rows.length, dz = Math.min(.75, 7.4 / R), sg = new T.SphereGeometry(.1, 12, 10), Dz = R * dz;
  cands.forEach(c => { const s = new T.Mesh(sg, sMat(COL.sky, .95)); s.position.set(fx(c.f), .3, -Dz / 2 + dz * (c.row + .5)); g.add(s); });
  o.rows.forEach((r, i) => parts.push([-5.6, .25, -Dz / 2 + dz * (i + .5), r]));
  clusters.forEach((c, ci) => { const x0 = fx(c.f0) - .12, x1 = fx(c.f1) + .12, b = new T.Mesh(new T.BoxGeometry(x1 - x0, .8, Dz + .3), bMat(COL.pink, .2)); b.position.set((x0 + x1) / 2, .4, 0); g.add(b); g.add(new T.LineSegments(new T.EdgesGeometry(new T.BoxGeometry(x1 - x0, .8, Dz + .3)), lMat(COL.pink, .8)).translateX((x0 + x1) / 2).translateY(.4)); parts.push([(x0 + x1) / 2, 1.05, ci % 2 ? Dz / 2 + .2 : -Dz / 2, `${c.f.toFixed(2)} Hz ×${c.n}`]); });
  [0, 5, 10, 15, 20, 25].forEach(f => parts.push([fx(f), .05, Dz / 2 + .7, f + (f === 25 ? ' Hz' : '')]));
  return { g, parts };
};
V.powIt = (G, hist, o = {}) => {
  const mt = V.matrix(G, { w: 4.2, d: 4.2, h: 2.2, name: '|Ĝ|', label: o.label }), bars = [], g = new T.Group(), parts = [];
  for (let i = 0; i < 5; i++) { const b = new T.Mesh(new T.BoxGeometry(.7, 1, .7).translate(0, .5, 0), sMat(COL.pink, .95)); b.position.set(0, 0, -1.8 + i * .9); g.add(b); bars.push(b); parts.push([.8, .1, -1.8 + i * .9, '' + (i + 1)]); }
  let fr = 0; parts.push([0, 3.6, 0, () => L('iter') + Math.min(fr, hist.length - 1)]);
  const tick = q => { fr = Math.floor(q / .9) % (hist.length + 3); const v = hist[Math.min(fr, hist.length - 1)]; bars.forEach((b, i) => b.scale.y = Math.max(.03, v[i] * 3)); };
  tick(0); return V.comp([mt, -2.4, 0, 0], [{ g, parts, tick }, 3, 0, 0]);
};
V.mini = (Ms, o = {}) => {
  const items = Ms.map((M, k) => { const it = V.matrix(M, { w: 1.6, d: 2.9, h: .9, name: o.name, signed: true, block: [2, 2], label: o.labels[k], ly: .1 }); return [it, -4.2 + (k % 5) * 2.1, 0, k < 5 ? -1.9 : 2.1]; });
  const c = V.comp(...items); c.tick = q => { const cur = Math.floor(q / .8) % Ms.length; items.forEach(([it], k) => { it.g.position.y = k === cur ? .7 : 0; }); }; return c;
};

/* ---------------- runtime ---------------- */
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const $ = s => document.querySelector(s);
function texify(html) { return window.katex ? html.replace(/\$([^$]+)\$/g, (_, m) => katex.renderToString(m, { throwOnError: false })) : html; }
const other = LANG === 'zh' ? 'en' : 'zh';
const href = (k, lg) => MODE === 'web' ? `${k}-${lg}.html` : LINKS[lg][k];
function run(cfg) {
  const nav = METHODS.map(([k, n]) => k === cfg.key ? `<span class="on" aria-current="page">${n}</span>` : (href(k, LANG) ? `<a href="${href(k, LANG)}">${n}</a>` : `<span>${n}</span>`)).join('');
  const sw = href(cfg.key, other) ? `<a class="lang" href="${href(cfg.key, other)}" lang="${other === 'zh' ? 'zh-CN' : 'en'}">${L('lang')}</a>` : '';
  $('#nav').innerHTML = nav + sw;
  $('#facts').innerHTML = cfg.facts[MODE].map(([b, s]) => `<div><b>${esc(tr(b))}</b><span>${esc(tr(s))}</span></div>`).join('');
  D = makeData(); Object.assign(D, cfg.compute ? cfg.compute(D) : {});
  const steps = [Object.assign({ name: S.overview }, cfg.overview)].concat(cfg.steps);
  steps.forEach(s => { s.flowT = tr(s.flow); s.nameT = tr(s.name); });
  const view = $('#view'), reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
  const renderer = new T.WebGLRenderer({ antialias: true }); renderer.setPixelRatio(Math.min(2, devicePixelRatio)); renderer.setClearColor(COL.deep); view.prepend(renderer.domElement);
  const scene = new T.Scene(); scene.fog = new T.Fog(COL.deep, 50, 200);
  const camera = new T.PerspectiveCamera(38, 1, .1, 800);
  scene.add(new T.HemisphereLight(0xd8eeff, 0x0a2540, .95)); const dl = new T.DirectionalLight(0xffffff, .75); dl.position.set(-20, 40, 25); scene.add(dl);
  const gh = new T.GridHelper(600, 150, 0x123c66, 0x0f3156); gh.position.y = -.4; gh.material.transparent = true; gh.material.opacity = .5; scene.add(gh);
  const controls = new T.OrbitControls(camera, renderer.domElement); controls.enableDamping = true; controls.maxPolarAngle = 1.48; controls.minDistance = 5; controls.maxDistance = 260;
  const posOf = i => { const r = Math.floor(i / 3), c = r % 2 ? 2 - i % 3 : i % 3; return V3(c * 15, 0, -r * 17); };
  const labels = $('#labels'), stations = cfg.steps.map((s, i) => {
    const o = s.build(V, D), P = posOf(i), g = new T.Group(); g.position.copy(P); g.add(plate()); g.add(o.g); scene.add(g);
    const mats = [], tips = []; g.traverse(x => { if (x.material) { const ms = Array.isArray(x.material) ? x.material : [x.material]; ms.forEach(m => { m.transparent = true; if (m.userData.base == null) m.userData.base = m.opacity; mats.push(m); }); } if (x.isInstancedMesh && x.userData.tip) tips.push(x); });
    const sl = document.createElement('div'); sl.className = 'sl'; sl.innerHTML = `<b>${i + 1}</b>${esc(s.nameT)}`; labels.append(sl);
    const parts = (o.parts || []).map(p => { const el = document.createElement('div'); el.className = 'pl'; labels.append(el); return { el, v: V3(p[0], p[1], p[2]).add(P), t: p[3] }; });
    return { g, P, mats, tips, tick: o.tick, fade: 1, sl, parts, cam: s.cam || 1 };
  });
  const dot = (() => { const c = document.createElement('canvas'); c.width = c.height = 64; const x = c.getContext('2d'), gr = x.createRadialGradient(32, 32, 0, 32, 32, 32); gr.addColorStop(0, 'rgba(255,255,255,1)'); gr.addColorStop(.35, 'rgba(255,255,255,.6)'); gr.addColorStop(1, 'rgba(255,255,255,0)'); x.fillStyle = gr; x.fillRect(0, 0, 64, 64); return new T.CanvasTexture(c); })();
  const links = stations.slice(1).map((st, i) => {
    const A = stations[i].P, B = st.P, d = B.clone().sub(A), horiz = Math.abs(d.x) > Math.abs(d.z), u = horiz ? V3(Math.sign(d.x), 0, 0) : V3(0, 0, Math.sign(d.z)), off = horiz ? 5.6 : 4.6;
    const s0 = A.clone().addScaledVector(u, off).setY(.3), s1 = B.clone().addScaledVector(u, -off).setY(.3), cur = new T.CubicBezierCurve3(s0, s0.clone().addScaledVector(u, 2.5).setY(3.2), s1.clone().addScaledVector(u, -2.5).setY(3.2), s1);
    const tube = new T.Mesh(new T.TubeGeometry(cur, 48, .04, 6), bMat(COL.sky, .35)); scene.add(tube);
    const NP = 26, geo = new T.BufferGeometry(); geo.setAttribute('position', new T.BufferAttribute(new Float32Array(NP * 3), 3));
    const pm = new T.PointsMaterial({ size: .42, map: dot, color: COL.sky, transparent: true, depthWrite: false, blending: T.AdditiveBlending, opacity: .7 }), pts = new T.Points(geo, pm); pts.frustumCulled = false; scene.add(pts);
    return { cur, geo, pm, NP, tube, ph: 0 };
  });
  let active = 0, isolate = true, tw = null, W = 1, H = 1, playing = null, pend = null;
  const tipEl = $('#tip');
  const camFor = i => {
    const a = W / H, tn = Math.tan(19 * Math.PI / 180);
    if (i === 0) { const xs = stations.map(s => s.P.x), zs = stations.map(s => s.P.z), cx = (Math.min(...xs) + Math.max(...xs)) / 2, cz = (Math.min(...zs) + Math.max(...zs)) / 2, hw = (Math.max(...xs) - Math.min(...xs)) / 2 + 7.5, hd = (Math.max(...zs) - Math.min(...zs)) / 2 + 6.5, d = Math.max(hw / (tn * Math.min(a, 1.8)), hd * .95 / tn) * 1.05, dir = V3(-.1, .78, .62).normalize(); const tg = V3(cx, 0, cz); return { t: tg, p: tg.clone().addScaledVector(dir, d) }; }
    const st = stations[i - 1], d = Math.max(14, 7.6 / (tn * Math.min(a, 1.7))) * st.cam, tg = st.P.clone().add(V3(0, 1.5, 0)); return { t: tg, p: tg.clone().addScaledVector(V3(-.34, .58, .74).normalize(), d) };
  };
  const flyTo = (i, instant) => { const c = camFor(i); if (instant || reduce) { camera.position.copy(c.p); controls.target.copy(c.t); tw = null; } else tw = { s: performance.now(), d: 1200, p0: camera.position.clone(), t0: controls.target.clone(), p1: c.p, t1: c.t }; scene.fog.far = Math.max(200, c.p.distanceTo(c.t) * 2.4); };
  const stepsEl = $('#steps');
  stepsEl.innerHTML = steps.map((s, i) => `<li><button type="button" id="step-${i}" data-i="${i}"><i>${i || '◎'}</i><span>${esc(s.nameT)}${s.flowT ? `<small>${esc(s.flowT)}</small>` : ''}</span></button></li>`).join('');
  const go = (i, instant) => {
    active = (i + steps.length) % steps.length; stepsEl.querySelectorAll('button').forEach((b, k) => k === active ? b.setAttribute('aria-current', 'step') : b.removeAttribute('aria-current'));
    const s = steps[active], sd = tr(s.dims), sn = MODE === 'thesis' ? tr(s.note) : null, stx = tr(s.tex), th = MODE === 'thesis' ? tr(s.th) : null;
    $('#dt').innerHTML = `<h2>${active ? active + '. ' : ''}${esc(s.nameT)}</h2><div class="tex"></div>${texify(tr(s.html) || '')}${th ? texify(th) : ''}${sd ? `<div class="dims">${sd.split('|').map(x => `<span>${esc(x.trim())}</span>`).join('')}</div>` : ''}${sn ? `<div class="mcu"><b>${L('mcu')}</b>${texify(sn)}</div>` : ''}`;
    const tx = $('#dt .tex'); if (stx && window.katex) katex.render(stx, tx, { displayMode: true, throwOnError: false }); else tx.textContent = stx || '';
    stations.forEach((st, k) => st.sl.classList.toggle('on', k === active - 1)); flyTo(active, instant);
  };
  stepsEl.addEventListener('click', e => { const b = e.target.closest('button'); if (b) { stop(); go(+b.dataset.i); } });
  const pb = $('#play'), pl0 = pb.textContent, pl1 = pb.dataset.pause;
  const stop = () => { if (playing) { clearInterval(playing); playing = null; pb.setAttribute('aria-pressed', 'false'); pb.textContent = pl0; } };
  $('#prev').onclick = () => { stop(); go(active - 1); }; $('#next').onclick = () => { stop(); go(active + 1); };
  pb.onclick = () => { if (playing) return stop(); playing = setInterval(() => go(active + 1), 7500); pb.setAttribute('aria-pressed', 'true'); pb.textContent = pl1; go(active + 1); };
  $('#home').onclick = () => { stop(); go(0); };
  $('#iso').onclick = () => { isolate = !isolate; $('#iso').setAttribute('aria-pressed', String(isolate)); };
  addEventListener('keydown', e => { if (e.target.closest && e.target.closest('input,textarea')) return; if (e.key === 'ArrowRight') { stop(); go(active + 1); } if (e.key === 'ArrowLeft') { stop(); go(active - 1); } });
  const cv = renderer.domElement, ray = new T.Raycaster(), mv = new T.Vector2();
  cv.addEventListener('pointermove', e => { const r = cv.getBoundingClientRect(); mv.set((e.clientX - r.left) / r.width * 2 - 1, -(e.clientY - r.top) / r.height * 2 + 1); pend = [e.clientX - r.left, e.clientY - r.top]; });
  cv.addEventListener('pointerleave', () => { pend = null; tipEl.style.display = 'none'; });
  const resize = () => { W = view.clientWidth || 1; H = view.clientHeight || 1; renderer.setSize(W, H, false); camera.aspect = W / H; camera.updateProjectionMatrix(); };
  const ro = new ResizeObserver(resize); ro.observe(view); resize();
  const t0 = performance.now(), pv = new T.Vector3(); let fc = 0;
  const frame = now => {
    const q = (now - t0) / 1000;
    if (tw) { const k = Math.min(1, (now - tw.s) / tw.d), e = k < .5 ? 4 * k * k * k : 1 - (-2 * k + 2) ** 3 / 2; camera.position.lerpVectors(tw.p0, tw.p1, e); controls.target.lerpVectors(tw.t0, tw.t1, e); if (k >= 1) tw = null; }
    controls.update();
    stations.forEach((st, i) => { const on = active === 0 || i === active - 1, tg = on ? 1 : (isolate ? .07 : .35); st.fade += (tg - st.fade) * .09; st.mats.forEach(m => { m.opacity = m.userData.base * st.fade; }); st.g.visible = st.fade > .02; if (st.tick && on) st.tick(reduce ? .5 : q); });
    links.forEach((Lk, i) => { const into = active > 0 && i === active - 2, out = active > 0 && i === active - 1, on = active === 0 || into || out; Lk.pm.color.setHex(into ? COL.pink : COL.sky); Lk.pm.opacity = on ? (into ? 1 : .6) : (isolate ? .06 : .25); Lk.tube.material.opacity = on ? .4 : .08; Lk.ph += reduce ? 0 : (into ? .006 : .0025); const a = Lk.geo.attributes.position.array; for (let k = 0; k < Lk.NP; k++) { const p = Lk.cur.getPoint((k / Lk.NP + Lk.ph) % 1); a[3 * k] = p.x; a[3 * k + 1] = p.y; a[3 * k + 2] = p.z; } Lk.geo.attributes.position.needsUpdate = true; });
    stations.forEach((st, i) => { const on = active - 1 === i; pv.copy(st.P).add(V3(-5.4, 0, 4.7)).project(camera); const vis = pv.z < 1 && st.fade > .15; st.sl.style.display = vis ? '' : 'none'; if (vis) { st.sl.style.left = ((pv.x + 1) / 2 * W) + 'px'; st.sl.style.top = ((1 - pv.y) / 2 * H) + 'px'; st.sl.style.opacity = active === 0 || on ? 1 : .55; }
      st.parts.forEach(p => { if (!on) { p.el.style.display = 'none'; return; } pv.copy(p.v).project(camera); if (pv.z > 1 || Math.abs(pv.x) > 1.1 || Math.abs(pv.y) > 1.1) { p.el.style.display = 'none'; return; } p.el.style.display = ''; const txt = typeof p.t === 'function' ? p.t() : p.t; if (p.el.textContent !== txt) p.el.textContent = txt; p.el.style.left = ((pv.x + 1) / 2 * W) + 'px'; p.el.style.top = ((1 - pv.y) / 2 * H) + 'px'; p.el.style.visibility = txt ? 'visible' : 'hidden'; }); });
    if (pend && active > 0 && !tw && (fc++ % 3 === 0)) { ray.setFromCamera(mv, camera); const h = ray.intersectObjects(stations[active - 1].tips, false)[0]; if (h && h.instanceId != null) { tipEl.textContent = h.object.userData.tip(h.instanceId); tipEl.style.display = 'block'; tipEl.style.left = Math.min(pend[0] + 14, W - tipEl.offsetWidth - 6) + 'px'; tipEl.style.top = (pend[1] + 14) + 'px'; } else tipEl.style.display = 'none'; }
    renderer.render(scene, camera); requestAnimationFrame(frame);
  };
  $('#load').remove(); go(0, true); requestAnimationFrame(frame);
  results(cfg, steps);
}
function results(cfg, steps) {
  const ids = cfg.results(D), hasZ = ids.some(m => m.z != null), hasP = ids.some(m => m.phi), used = new Set();
  const rows = TRUE.map((m, k) => { let best = -1, bd = 1e9; ids.forEach((x, j) => { const d = Math.abs(x.f - m.f) / m.f; if (d < .08 && d < bd && !used.has(j)) { bd = d; best = j; } }); if (best >= 0) used.add(best); return { m, k, x: ids[best] }; });
  const extra = ids.filter((_, j) => !used.has(j));
  const tbl = rows.map(({ m, k, x }) => `<tr><td>${L('mode')}${k + 1}</td><td>${m.f.toFixed(3)}</td><td${x ? ' class="hit"' : ''}>${x ? x.f.toFixed(3) : L('miss')}</td><td>${x ? ((x.f - m.f) / m.f * 100).toFixed(2) + '%' : ''}</td>${hasZ ? `<td>${(m.z * 100).toFixed(1)}%</td><td>${x && x.z != null ? (x.z * 100).toFixed(2) + '%' : ''}</td>` : ''}${hasP ? `<td>${x && x.phi ? mac(x.phi, PHI[k]).toFixed(3) : ''}</td>` : ''}</tr>`).join('');
  const sep = LANG === 'zh' ? '，' : ', ';
  let side;
  if (MODE === 'thesis') {
    const bench = (i, unit, f) => { const mx = Math.max(...BENCH.map(b => b[i])); return BENCH.map(b => `<div class="row${cfg.bench.includes(b[0]) ? ' on' : ''}"><span>${b[0]}</span><div class="bar" style="width:${(b[i] / mx * 100).toFixed(1)}%"></div><span>${f(b[i])}${unit}</span></div>`).join(''); };
    side = `<div class="bench"><h2>${L('benchT')}</h2><h3>${L('benchTime')}</h3>${bench(1, ' ms', v => v.toLocaleString('en-US', { maximumFractionDigits: 1 }))}<h3>${L('benchMem')}</h3>${bench(2, ' B', v => v.toLocaleString('en-US'))}</div>`;
  } else {
    const hd = GLANCE.head[LANG];
    side = `<div><h2>${L('glanceT')}</h2><div class="scroll"><table class="glance"><thead><tr>${hd.map(h => `<th>${h}</th>`).join('')}</tr></thead><tbody>${GLANCE.rows.map(r => `<tr${r[0] === cfg.glance ? ' class="on"' : ''}>${r.map(c => `<td>${esc(tr(c))}</td>`).join('')}</tr>`).join('')}</tbody></table></div></div>`;
  }
  const fs = TRUE.map(m => m.f.toFixed(3)).join(' / ');
  const note = MODE === 'thesis'
    ? t(`演示数据为合成记录：5 个测点，50 Hz，3000 点（60 s），四个模态取论文 120 s 同记录共识频率 ${fs} Hz，阻尼 2.0 / 1.5 / 1.2 / 1.0%，振型取五层剪切框架形状，另加白噪声。页面在浏览器中按论文参数（Welch 512 点 Hann、50% 重叠、2048 点 FFT；ERA p = 15, q = 10；SSI i = 10 等）以 float64 实时运行算法。特征值在此用特征多项式求根、SVD 用单边 Jacobi，属演示实现，不等同于 MCU 上的 TinyMath（float32、Hessenberg + 移位 QR）。右侧板上数据取自论文实测表，不是本页计算结果。`,
        `The demo data are a synthetic record: 5 sensors, 50 Hz, 3,000 samples (60 s). The four modes use the thesis 120-s same-record consensus frequencies ${fs} Hz, damping 2.0 / 1.5 / 1.2 / 1.0%, five-storey shear-frame mode shapes, plus white noise. The page runs each algorithm live in the browser in float64 with the thesis parameters (Welch 512-point Hann, 50% overlap, 2048-point FFT; ERA p = 15, q = 10; SSI i = 10, and so on). Eigenvalues here come from characteristic-polynomial roots and the SVD from one-sided Jacobi; this is a demonstration implementation, not the MCU's TinyMath (float32, Hessenberg + shifted QR). The board figures on the right are taken from the thesis measurement tables, not computed on this page.`)
    : t(`演示数据为合成记录：一座均匀五层剪切框架（每层一个加速度计），白噪声激励下的前四阶模态 ${fs} Hz，阻尼 2.0 / 1.5 / 1.2 / 1.0%，另加测量噪声；50 Hz 采样 60 s。所有算法都在浏览器中实时运行（Welch 512 点 Hann、50% 重叠、2048 点 FFT；ERA p = 15, q = 10；SSI i = 10）。参数是为演示选取的典型值，换一条记录需要重新检查。`,
        `The demo data are synthetic: a uniform five-storey shear frame with one accelerometer per floor, white-noise excitation, first four modes at ${fs} Hz with damping 2.0 / 1.5 / 1.2 / 1.0%, plus measurement noise; 60 s sampled at 50 Hz. Every algorithm runs live in your browser (Welch 512-point Hann, 50% overlap, 2048-point FFT; ERA p = 15, q = 10; SSI i = 10). These are typical settings chosen for the demonstration; a different record needs them checked again.`);
  $('#res').innerHTML = `<div class="flow" aria-label="${L('flow')}">${steps.slice(1).map((s, i) => `${i ? '<i>→</i>' : ''}<span>${esc(s.flowT || s.nameT)}</span>`).join('')}</div>
  <div><h2>${L('resT')}</h2><div class="scroll"><table><thead><tr><th>${LANG === 'zh' ? '模态' : 'Mode'}</th><th>${L('truef')}</th><th>${L('idf')}</th><th>${L('dev')}</th>${hasZ ? `<th>${L('truez')}</th><th>${L('idz')}</th>` : ''}${hasP ? '<th>MAC</th>' : ''}</tr></thead><tbody>${tbl}</tbody></table></div>
  ${extra.length ? `<p class="extra">${L('other')}${extra.map(x => x.f.toFixed(3) + ' Hz').join(sep)}</p>` : ''}${cfg.extra ? `<p class="extra">${tr(cfg.extra)}</p>` : ''}</div>
  ${side}<p class="note">${tr(note)}</p>`;
}
window.TSID = { lang: LANG, mode: MODE, t, tr, data: makeData, start(cfg) { try { run(cfg); } catch (e) { console.error(e); const v = $('#view'); if (v) v.insertAdjacentHTML('beforeend', `<p class="err">${L('err')}${esc(e.message)}</p>`); } }, K: { FS, DT, NS, NCH, SEG, HOP, NFFT, NB, DF, TRUE, PHI, PAIRS }, N: { powIt, fft, xcorr, svd, eig, modal, realify, mac, cmac, peaks, cluster, era, ssi, itd, efdd, pairwise, mul, tp, inv, zeros } };
}
