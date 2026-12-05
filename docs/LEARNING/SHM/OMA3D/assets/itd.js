{
const { K, N, t } = TSID;
const PN = K.PAIRS.map(([a, b]) => `${a + 1}–${b + 1}`), DEMO = 3;
window.TSID_M = {
  key: 'itd', bench: ['ITD'], glance: 'ITD',
  facts: {
    thesis: [['ω, φ', t('输出：频率候选（振型取自 CPSD）', 'Output: frequency candidates (shapes from the CPSD)')], ['498.2 ms', t('ESP32-S3 上 60 s 回放', '60-s replay on the ESP32-S3')], [t('10 对 × 4 状态', '10 pairs × 4 states'), t('每对一个 4 × 4 系统', 'One 4 × 4 system per pair')], ['float64', t('最小二乘拟合的中间量', 'Least-squares intermediates')]],
    web: [['ω', t('输出：频率（振型取自 CPSD）', 'Output: frequencies (shapes from the CPSD)')], [t('10 对 × 4 状态', '10 pairs × 4 states'), t('每对一个 4 × 4 系统', 'One 4 × 4 system per pair')], ['M₂ ≈ A M₁', t('错开一步的最小二乘', 'One-step-shifted least squares')], [t('聚类', 'Clustering'), t('汇总各对的极点', 'Pools the poles of all pairs')]]
  },
  compute(D) {
    const I = N.itd(D.Y), F = D.fdd();
    const poles = I.runs.flatMap(r => r.ev.map(e => { const lr = Math.log(Math.hypot(e.l.r, e.l.i)), li = Math.atan2(e.l.i, e.l.r), f = Math.abs(li) / (2 * Math.PI * K.DT); return { l: e.l, f, z: -lr / Math.hypot(lr, li), ok: Math.abs(e.l.i) > 1e-9 && f > .5 && f < 24.5 }; }));
    const shapes = I.clusters.map(c => { const k = Math.round(c.f / K.DF), u = F.U[k]; return { f: c.f, n: c.n, phi: N.realify(u.r.map((x, i) => ({ r: x, i: u.i[i] }))) }; });
    return { I, poles, shapes, run: I.runs[DEMO] };
  },
  overview: {
    tex: '\\hat R_{ab}[\\ell]\\ \\to\\ M_2\\simeq A_{ab}M_1\\ \\to\\ \\lambda(A_{ab})\\ \\to\\ \\text{cluster}',
    html: t('<p>ITD 不做频域变换。白噪声激励假设下，正时滞的响应相关函数是各阶模态自由衰减之和，可以像自由振动记录一样直接拟合。</p><p>本演示对 10 个非冗余通道对分别拟合 4 状态（两阶模态）的离散系统，特征值换算成频率后汇总，再按频率窗聚类。每对只看两个通道，单对最多表示两阶模态，容易漏阶或把一阶分裂成两簇。</p>',
      '<p>ITD needs no frequency transform. Under white-noise excitation the response correlation at positive lags is a sum of modal free decays, so it can be fitted like a free-vibration record.</p><p>This demo fits a 4-state (two-mode) discrete system to each of the 10 non-redundant channel pairs, converts the eigenvalues to frequencies, pools them and clusters them by frequency. Each pair sees only two channels and can represent at most two modes, so modes are easily missed or split into two clusters.</p>'),
    dims: t('输入 5 × 3000|10 对 × 101 时滞|输出聚类频率', 'Input 5 × 3000|10 pairs × 101 lags|Output clustered frequencies')
  },
  steps: [
    { name: t('原始加速度响应', 'Raw acceleration response'), flow: 'y: 5 × 3000',
      tex: '\\mathbf y[t]\\in\\mathbb R^{5},\\qquad t=0,\\dots,2999',
      html: t('<p>五通道同步输入。ITD 处理的是通道对，因此只要求每一对内部时间对齐。</p>', '<p>Synchronised five-channel input. ITD works on channel pairs, so only the two channels within each pair need to be time-aligned.</p>'),
      dims: t('5 通道|50 Hz|60 s', '5 channels|50 Hz|60 s'),
      build: (V, D) => V.signals(D.Y) },
    { name: t('NExT 互相关', 'NExT cross-correlation'), flow: 'R̂ab: 10 × 101',
      tex: '\\widehat R_{ab}[\\ell]=\\frac{1}{N}\\sum_{t=0}^{N-1-\\ell}y_a[t]\\,y_b[t+\\ell],\\qquad \\ell=0,\\dots,100',
      html: t('<p>对 $a<b$ 的 10 个通道对求互相关，时滞 0–100 个采样（2 s）。每道曲线都像一段多模态叠加的自由衰减：低阶的慢振荡上叠着高阶的快振荡。各道按自身最大值归一显示。</p>',
        '<p>Cross-correlations of the 10 pairs with $a<b$, lags 0–100 samples (2 s). Each trace looks like a multi-mode free decay: fast high-mode oscillation riding on the slow low mode. Each trace is normalised by its own maximum.</p>'),
      dims: t('10 对|101 个时滞|N = 3000', '10 pairs|101 lags|N = 3,000'),
      build: (V, D) => V.decay(D.I.runs.map(r => ({ y: r.R, label: `R${r.a + 1}${r.b + 1}` })), { n: 101, D: 7.2, xl: t('时滞 ℓ = 0 → 100（2 s）', 'Lag ℓ = 0 → 100 (2 s)') }) },
    { name: t('错位矩阵 M₁, M₂', 'Shifted matrices M₁, M₂'), flow: '2 × (4 × 97)',
      tex: '(M_1)_{kc}=\\widehat R_{ab}[k+c],\\qquad (M_2)_{kc}=\\widehat R_{ab}[k+c+1],\\qquad k=0..3,\\ c=0..96',
      html: t('<p>以通道对 ' + PN[DEMO] + ' 为例。同一条相关序列排成 4 行 97 列的 Hankel 形式，$M_2$ 比 $M_1$ 整体晚一个采样。白色高亮同一个时滞值 $\\hat R[\\ell]$ 在两个矩阵中的位置：它在 $M_1$ 中沿反对角线排列，在 $M_2$ 中向左错开一列。</p><p>每一列是一个 4 维状态快照，$M_1\\to M_2$ 就是状态往前走一步。</p>',
        '<p>Pair ' + PN[DEMO] + ' as the example. The same correlation sequence is arranged as a 4 × 97 Hankel matrix; $M_2$ is one sample later than $M_1$. White highlights where one lag value $\\hat R[\\ell]$ sits in both: along an anti-diagonal in $M_1$, shifted one column left in $M_2$.</p><p>Each column is a 4-dimensional state snapshot, and $M_1\\to M_2$ is the state advancing one step.</p>'),
      dims: t('M₁, M₂ ∈ ℝ^{4×97}|每对一组', 'M₁, M₂ ∈ ℝ^{4×97}|one set per pair'),
      build: (V, D) => V.comp(
        [V.matrix(D.run.M1, { cx: .094, cz: .5, h: 1.6, signed: true, name: 'M₁', label: 'M₁ = R[k+c]', lag: (i, j) => i + j, lags: [...Array(101).keys()], period: .3 }), 0, 0, -1.6],
        [V.matrix(D.run.M2, { cx: .094, cz: .5, h: 1.6, signed: true, name: 'M₂', label: 'M₂ = R[k+c+1]', lag: (i, j) => i + j + 1, lags: [...Array(101).keys()], period: .3, lagLabel: l => TSID.tr(t(`高亮 R̂[${l}]`, `highlight R̂[${l}]`)) }), 0, 0, 1.6]) },
    { name: t('正则化最小二乘', 'Regularised least squares'), flow: 'A_ab: 4 × 4',
      tex: 'A_{ab}=M_2M_1^{\\mathsf T}\\big(M_1M_1^{\\mathsf T}+\\lambda I\\big)^{-1}',
      html: t('<p>求 $A_{ab}$ 使 $\\|M_2-A_{ab}M_1\\|_F$ 最小。$M_1M_1^{\\mathsf T}$ 只有 4 × 4，加一个很小的对角正则项 $\\lambda I$ 防止病态。演示中取 $\\lambda=10^{-6}\\operatorname{tr}(M_1M_1^{\\mathsf T})/4$。</p>',
        '<p>Find $A_{ab}$ minimising $\\|M_2-A_{ab}M_1\\|_F$. $M_1M_1^{\\mathsf T}$ is only 4 × 4; a small diagonal term $\\lambda I$ guards against ill-conditioning. The demo uses $\\lambda=10^{-6}\\operatorname{tr}(M_1M_1^{\\mathsf T})/4$.</p>'),
      dims: t('4 × 4 法方程|对角正则', '4 × 4 normal equations|diagonal regularisation'),
      note: t('固件在 float64 中完成这一步拟合，再在 float32 中求 4 × 4 矩阵的特征值。', 'The firmware does this fit in float64, then takes the 4 × 4 eigenvalues in float32.'),
      build: (V, D) => V.matrix(D.run.A, { w: 5, d: 5, h: 2.4, signed: true, lin: true, name: 'A', label: t(`A（通道对 ${PN[DEMO]}）`, `A (pair ${PN[DEMO]})`) }) },
    { name: t('特征值与极点', 'Eigenvalues and poles'), flow: t('40 个 λ', '40 × λ'),
      tex: 'f=\\frac{|\\arg\\lambda|}{2\\pi\\Delta t},\\qquad \\Delta t=0.02\\ \\mathrm s',
      html: D => t(`<p>10 个 4 × 4 矩阵共 40 个特征值，画在单位圆内。复共轭的一对给出同一个频率，两者各算一条候选。实特征值没有振荡，频率为 0 或 25 Hz，被排除。</p><p>本合成记录上 0.5–24.5 Hz 内共有 ${D.I.cands.length} 条候选。</p>`,
        `<p>Ten 4 × 4 matrices give 40 eigenvalues, drawn inside the unit circle. A complex-conjugate pair gives the same frequency; each counts as one candidate. Real eigenvalues do not oscillate (0 or 25 Hz) and are dropped.</p><p>This synthetic record yields ${D.I.cands.length} candidates between 0.5 and 24.5 Hz.</p>`),
      th: t('<p>论文 60 s 回放为 39 条。</p>', '<p>The thesis 60-s replay gives 39.</p>'),
      dims: D => t(`40 个特征值|${D.I.cands.length} 条带内候选`, `40 eigenvalues|${D.I.cands.length} in-band candidates`),
      build: (V, D) => V.zplane(D.poles, { label: false }) },
    { name: t('频率聚类', 'Frequency clustering'), flow: D => t(`${D.I.clusters.length} 个簇`, `${D.I.clusters.length} clusters`),
      tex: '|f-f_0|\\le 0.07\\max(f_0,\\,1\\ \\mathrm{Hz}),\\qquad n\\ge 3',
      html: D => t(`<p>候选按频率排序。从最低的未用候选 $f_0$ 开始，收进 $0.07\\max(f_0,1\\,\\mathrm{Hz})$ 以内的全部候选；数量不少于 3 则成簇，否则跳过 $f_0$。每行是一个通道对，蓝点是该对的候选，粉色框是成簇区间。</p><p>本记录聚出 ${D.I.clusters.length} 个簇：${D.I.clusters.map(c => c.f.toFixed(2) + ' Hz（' + c.n + '）').join('，')}。4 状态模型每对只能容纳两阶，高阶模态得到的支持分散，容易出现分裂和偏移。聚类只是候选管理的启发式规则：反复出现的数值候选未必是物理模态。</p>`,
        `<p>Sort the candidates by frequency. Starting from the lowest unused candidate $f_0$, gather every candidate within $0.07\\max(f_0,1\\,\\mathrm{Hz})$; three or more form a cluster, otherwise skip $f_0$. Each row is one pair, blue dots are its candidates, pink boxes are the clusters.</p><p>This record gives ${D.I.clusters.length} clusters: ${D.I.clusters.map(c => c.f.toFixed(2) + ' Hz (' + c.n + ')').join(', ')}. A 4-state model holds only two modes per pair, so support for the higher modes is spread thin and they split or shift. Clustering is a heuristic for managing candidates: a numerical candidate that recurs is not necessarily a physical mode.</p>`),
      th: t('<p>论文中 ITD 也漏掉了最高阶并把第二阶分裂。</p>', '<p>In the thesis ITD likewise missed the highest mode and split the second.</p>'),
      dims: t('容差 7%|至少 3 条', '7% tolerance|at least 3 members'),
      note: t('论文：频率聚类是候选管理的启发式规则，不是独立的稳定性证明；重复出现的数值候选未必是物理模态。', 'Thesis: frequency clustering is a candidate-management heuristic, not an independent stability proof; recurring numerical candidates need not be physical modes.'),
      build: (V, D) => V.dots(D.I.cands, D.I.clusters, { rows: PN }) },
    { name: t('振型', 'Mode shapes'), flow: t('φ 取自 CPSD', 'φ from the CPSD'),
      tex: '\\hat{\\boldsymbol\\phi}_r=\\mathbf u_1\\big(\\hat{\\mathbf G}_{yy}(\\hat f_r)\\big)',
      html: t('<p>两通道拟合给不出五测点振型。这里在每个保留频率处取 Welch 互谱矩阵的主奇异向量作为五通道振型，与 FDD 的做法相同。</p>',
        '<p>Two-channel fits cannot give five-sensor shapes. At each retained frequency the dominant singular vector of the Welch CPSD matrix is taken as the shape, exactly as in FDD.</p>'),
      dims: D => t(`${D.shapes.length} 组 × 5 测点`, `${D.shapes.length} shapes × 5 sensors`),
      build: (V, D) => V.building(D.shapes.map(s => ({ phi: s.phi, label: s.f.toFixed(2) + ' Hz' }))) }
  ],
  results: D => D.shapes.map(s => ({ f: s.f, phi: s.phi }))
};
}
