{
const { K, N, t } = TSID;
const PN = K.PAIRS.map(([a, b]) => `${a + 1}–${b + 1}`);
const zh = () => TSID.lang === 'zh';
const clus = (D, u) => D.PW.clusters.map(c => c.f.toFixed(3) + (zh() ? ' Hz（' + c.n + u + '）' : ' Hz (' + c.n + ')')).join(zh() ? '，' : ', ');
window.TSID_M = {
  key: 'ssi', bench: ['SSI', 'SSI-PW'], glance: 'SSI',
  facts: {
    thesis: [['ω, φ, ζ', t('输出：频率、振型与阻尼', 'Output: frequencies, shapes and damping')], ['5,583.5 ms', t('ESP32-S3 上 60 s 回放（原始完整版）', '60-s replay on the ESP32-S3 (original full version)')], ['81,932 B', t('采样峰值；成对变体 14,228 B', 'Sampled peak; pairwise variant 14,228 B')], ['50 × 50', t('块 Toeplitz，i = 10', 'Block Toeplitz, i = 10')]],
    web: [['ω, φ, ζ', t('输出：频率、振型与阻尼', 'Output: frequencies, shapes and damping')], ['50 × 50', t('块 Toeplitz，i = 10', 'Block Toeplitz, i = 10')], ['O↑ A = O↓', t('移位不变性', 'Shift invariance')], ['eig(A_s)', t('极点给出频率与阻尼', 'Poles give frequency and damping')]]
  },
  compute(D) { const S = N.ssi(D.Y, [0, 1, 2, 3, 4], 10, 10), PW = N.pairwise(ch => N.ssi(D.Y, ch, 12, 8)); return { S, PW, ok: S.poles.filter(p => p.ok) }; },
  overview: {
    tex: '\\boldsymbol\\Lambda_j\\to\\mathbf T_{1|i}\\xrightarrow{\\mathrm{SVD}}\\mathbf O_i\\to\\mathbf A_s=(\\mathbf O_i^{\\uparrow})^{+}\\mathbf O_i^{\\downarrow}\\xrightarrow{\\mathrm{eig}}(\\omega_i,\\zeta_i,\\boldsymbol\\phi_i)',
    html: t('<p>SSI-Cov 的关键是输出协方差满足 $\\boldsymbol\\Lambda_j=\\mathbf C\\mathbf A^{j-1}\\mathbf G$。按块排成 Toeplitz 矩阵后，它等于可观矩阵乘反向可控矩阵，SVD 截断即可得到可观矩阵 $\\mathbf O_i$。$\\mathbf O_i$ 的相邻块行之间正好差一个 $\\mathbf A$，上下错位的最小二乘就把 $\\mathbf A_s$ 解出来。</p><p>最后一步展示成对变体 SSI-PW。</p>',
      '<p>The key fact behind SSI-Cov is that the output covariances satisfy $\\boldsymbol\\Lambda_j=\\mathbf C\\mathbf A^{j-1}\\mathbf G$. Stacked into a block Toeplitz matrix they equal an observability matrix times a reversed controllability matrix, so a truncated SVD gives the observability matrix $\\mathbf O_i$. Neighbouring block rows of $\\mathbf O_i$ differ by exactly one $\\mathbf A$, and a least-squares fit between the shifted halves gives $\\mathbf A_s$.</p><p>The last step shows the pairwise variant SSI-PW.</p>'),
    th: t('<p>本页实现论文主公式的正时滞构造（与论文 SSI-COV-v2 的频率结果对应）。</p>', '<p>This page implements the positive-lag construction of the thesis main formula (matching the frequency results of the thesis SSI-COV-v2).</p>'),
    dims: t('输入 5 × 3000|T：50 × 50|O_i：50 × n', 'Input 5 × 3000|T: 50 × 50|O_i: 50 × n')
  },
  steps: [
    { name: t('原始加速度响应', 'Raw acceleration response'), flow: 'y: 5 × 3000',
      tex: '\\mathbf y_k\\in\\mathbb R^{5},\\qquad k=1,\\dots,3000',
      html: t('<p>五通道同步输入，已去均值。</p>', '<p>Synchronised five-channel input, mean removed.</p>'),
      dims: t('5 通道|50 Hz|60 s', '5 channels|50 Hz|60 s'),
      build: (V, D) => V.signals(D.Y) },
    { name: t('输出协方差 Λⱼ', 'Output covariances Λⱼ'), flow: 'Λ: 5 × 5 × 20',
      tex: '\\boldsymbol\\Lambda_j=\\frac{1}{N}\\sum_{k=1}^{N-j}\\mathbf y_{k+j}\\,\\mathbf y_k^{\\mathsf T}\\in\\mathbb R^{5\\times5},\\qquad j=0,1,\\dots,2i-1',
      html: t('<p>与 ERA 的相关块是同一种量，这里需要 $j = 0 \\ldots 19$。$\\boldsymbol\\Lambda_0$ 含测量噪声方差，下一步的 Toeplitz 只用 $j\\ge1$ 的块。</p>',
        '<p>The same quantity as the ERA correlation blocks; here $j = 0 \\ldots 19$ is needed. $\\boldsymbol\\Lambda_0$ contains the measurement-noise variance, so the Toeplitz in the next step uses only $j\\ge1$.</p>'),
      dims: t('20 个 5 × 5 块|i = 10', '20 blocks of 5 × 5|i = 10'),
      build: (V, D) => V.cube(D.S.L, { signed: true, sp: .8, xl: t('时滞 j = 0 → 19', 'Lag j = 0 → 19'), yl: t('行', 'row'), zl: t('列', 'column'), tip: (s, i, j, v) => `Λ${s}[${i + 1},${j + 1}] = ${v.toExponential(2)}` }) },
    { name: t('块 Toeplitz 矩阵', 'Block Toeplitz matrix'), flow: 'T: 50 × 50',
      tex: '\\mathbf T_{1|i}=\\begin{bmatrix}\\boldsymbol\\Lambda_i&\\cdots&\\boldsymbol\\Lambda_1\\\\\\vdots&\\ddots&\\vdots\\\\\\boldsymbol\\Lambda_{2i-1}&\\cdots&\\boldsymbol\\Lambda_i\\end{bmatrix}\\in\\mathbb R^{50\\times50}',
      html: t('<p>第 $r$ 块行、第 $s$ 块列放 $\\boldsymbol\\Lambda_{i+r-s}$，同一条对角线上是同一个时滞，这正是 Toeplitz 结构。白色高亮依次扫过 $\\boldsymbol\\Lambda_1\\ldots\\boldsymbol\\Lambda_{19}$：每个时滞占据一条块对角线，与 ERA 中 Hankel 的反对角线方向相反。</p><p>矩阵维度随通道数 × $i$ 增长，SVD 的代价增长得更快，因此 SSI 通常是这几种方法中最耗时的。</p>',
        '<p>Block row $r$, block column $s$ holds $\\boldsymbol\\Lambda_{i+r-s}$, so each diagonal carries a single lag: the Toeplitz structure. White sweeps through $\\boldsymbol\\Lambda_1\\ldots\\boldsymbol\\Lambda_{19}$; each lag occupies one block diagonal, the opposite direction to the anti-diagonals of the ERA Hankel.</p><p>The matrix size grows with channels × $i$ and the SVD cost grows faster still, which is why SSI is usually the most expensive of these methods.</p>'),
      dims: t('10 × 10 块|50 × 50', '10 × 10 blocks|50 × 50'),
      note: t('矩阵维度随 $n_\\mathrm{ch}i$ 增长，分解代价增长更快：原始完整 SSI 回放 5,583.5 ms，是六种方法中最慢的。', 'The matrix grows with $n_\\mathrm{ch}i$ and the decomposition cost faster still: the original full SSI replay takes 5,583.5 ms, the slowest of the six methods.'),
      build: (V, D) => V.matrix(D.S.T, { w: 7, d: 7, h: 2, signed: true, block: [5, 5], name: 'T', label: 'T₁|ᵢ', lag: (i, j) => 10 + Math.floor(i / 5) - Math.floor(j / 5), lagLabel: l => TSID.tr(t(`高亮 Λ${l}`, `highlight Λ${l}`)) }) },
    { name: t('SVD 与阶次截断', 'SVD and order truncation'), flow: D => `Σ: 50 → n = ${D.S.n}`,
      tex: '\\mathbf T_{1|i}=\\mathbf U\\boldsymbol\\Sigma\\mathbf V^{\\mathsf T}\\approx\\mathbf U_n\\boldsymbol\\Sigma_n\\mathbf V_n^{\\mathsf T}',
      html: D => t(`<p>与 ERA 相同的阶次规则（大于 $0.002\\sigma_1$ 的个数，取偶数并封顶）。Toeplitz 的噪声平台更低更平，本记录得到 $n = ${D.S.n}$${D.S.n === 8 ? '，正好是四对模态' : ''}。</p>`,
        `<p>The same order rule as ERA (count above $0.002\\sigma_1$, round to even, cap). The Toeplitz noise floor is lower and flatter; this record gives $n = ${D.S.n}$${D.S.n === 8 ? ', exactly four mode pairs' : ''}.</p>`),
      dims: D => `σ₁ = ${D.S.sv.S[0].toFixed(2)}|n = ${D.S.n}`,
      build: (V, D) => V.bars(D.S.sv.S, { keep: D.S.n, thr: .002 * D.S.sv.S[0], thrLabel: '0.002 σ₁' }) },
    { name: t('可观矩阵与错位', 'Observability matrix and shift'), flow: D => `O↑, O↓: 45 × ${D.S.n}`,
      tex: '\\mathbf O_i=\\mathbf U_n\\boldsymbol\\Sigma_n^{1/2}=\\begin{bmatrix}\\mathbf C\\\\\\mathbf C\\mathbf A\\\\\\vdots\\\\\\mathbf C\\mathbf A^{i-1}\\end{bmatrix},\\quad \\mathbf O_i^{\\downarrow}=\\mathbf O_i^{\\uparrow}\\mathbf A_s',
      html: t('<p>$\\mathbf O_i$ 有 10 个块行，每块行 5 行。$\\mathbf O_i^{\\uparrow}$ 去掉最后一个块行，$\\mathbf O_i^{\\downarrow}$ 去掉第一个块行；两者沿行方向错开 5 行摆放，同一行高度上的两段恰好相差一个 $\\mathbf A$。这是“移位不变性”。</p>',
        '<p>$\\mathbf O_i$ has 10 block rows of 5 rows each. $\\mathbf O_i^{\\uparrow}$ drops the last block row and $\\mathbf O_i^{\\downarrow}$ the first; they are drawn offset by 5 rows, so the two pieces at the same height differ by exactly one $\\mathbf A$. This is shift invariance.</p>'),
      dims: D => t(`O_i：50 × ${D.S.n}|错开 1 个块行`, `O_i: 50 × ${D.S.n}|shifted by 1 block row`),
      build: (V, D) => { const cz = 7 / 50; return V.comp(
        [V.matrix(D.S.Ou, { cx: .32, cz, h: 1.6, signed: true, block: [5, 100], name: 'O↑', label: t('O↑（块行 1–9）', 'O↑ (block rows 1–9)') }), -2.2, 0, -2.5 * cz],
        [V.matrix(D.S.Od, { cx: .32, cz, h: 1.6, signed: true, block: [5, 100], name: 'O↓', label: t('O↓（块行 2–10）', 'O↓ (block rows 2–10)') }), 2.2, 0, 2.5 * cz]); } },
    { name: t('最小二乘求 A_s', 'Least squares for A_s'), flow: D => `A_s: ${D.S.n} × ${D.S.n}`,
      tex: '\\mathbf A_s=(\\mathbf O_i^{\\uparrow})^{+}\\mathbf O_i^{\\downarrow}=\\big(\\mathbf O_i^{\\uparrow\\mathsf T}\\mathbf O_i^{\\uparrow}\\big)^{-1}\\mathbf O_i^{\\uparrow\\mathsf T}\\mathbf O_i^{\\downarrow}',
      html: t('<p>45 个方程、$n$ 个未知列，超定，用伪逆求最小二乘解。$\\mathbf C$ 直接取 $\\mathbf O_i$ 的第一个块行。</p>',
        '<p>45 equations for $n$ unknown columns: overdetermined, solved in the least-squares sense with the pseudoinverse. $\\mathbf C$ is simply the first block row of $\\mathbf O_i$.</p>'),
      dims: D => t(`${D.S.n} × ${D.S.n}|C：5 × ${D.S.n}`, `${D.S.n} × ${D.S.n}|C: 5 × ${D.S.n}`),
      build: (V, D) => V.matrix(D.S.A, { w: 6, d: 6, h: 2.4, signed: true, lin: true, name: 'A_s', label: 'A_s' }) },
    { name: t('特征值与极点', 'Eigenvalues and poles'), flow: 'λᵢ → (ω, ζ)',
      tex: 's_i=\\frac{\\ln\\lambda_i}{\\Delta t},\\qquad \\omega_i=|s_i|,\\qquad \\zeta_i=-\\frac{\\Re s_i}{|s_i|}',
      html: t('<p>与 ERA 相同的换算。粉色为通过频率与阻尼门限的极点，柱高表示 $1-|\\lambda|$。阻尼估计的方差通常比频率大得多。</p>',
        '<p>The same conversion as ERA. Pink: poles that pass the frequency and damping gates; bar height is $1-|\\lambda|$. Damping estimates usually scatter far more than frequencies.</p>'),
      dims: D => t(`${D.S.n} 个极点|${D.ok.length} 个通过门限`, `${D.S.n} poles|${D.ok.length} pass the gates`),
      note: t('论文：小 Toeplitz 矩阵上的阻尼估计在单精度下方差偏大，可通过多方法共识平均部分缓解。', 'Thesis: damping from a small Toeplitz matrix in single precision has high variance, partly eased by averaging across methods.'),
      build: (V, D) => V.zplane(D.S.poles) },
    { name: t('振型', 'Mode shapes'), flow: 'φ = C v',
      tex: '\\boldsymbol\\phi_i=\\mathbf C\\,\\mathbf v_i',
      html: t('<p>右特征向量经输出矩阵映射回五个测点。</p>', '<p>The right eigenvectors are mapped back to the five sensors through the output matrix.</p>'),
      dims: D => t(`${D.ok.length} 阶 × 5 测点`, `${D.ok.length} modes × 5 sensors`),
      build: (V, D) => V.building(D.ok.map(p => ({ phi: p.phi, label: `${p.f.toFixed(2)} Hz  ζ ${(p.z * 100).toFixed(1)}%` }))) },
    { name: t('成对变体 SSI-PW', 'Pairwise variant SSI-PW'), flow: '10 × (24 × 24)',
      tex: '\\binom{5}{2}=10,\\qquad \\mathbf T^{(ab)}\\in\\mathbb R^{24\\times24}\\ \\ (i=12)',
      html: D => t(`<p>10 个两通道 Toeplitz 依次分解（升起的是当前一对）。单对阶次上限取 8。共 ${D.PW.cands.length} 条带内候选，7% 规则聚类得到：${clus(D, ' 条')}。</p><p>每次只需一个小矩阵，内存和时间都下降，但候选集本身不能证明识别质量相同；同一阶模态在不同通道对上可能给出略有偏差的重复候选，需要合并。</p>`,
        `<p>Ten two-channel Toeplitz matrices decomposed in turn (the raised one is the current pair). Per-pair order capped at 8. ${D.PW.cands.length} in-band candidates in total, clustered by the 7% rule: ${clus(D, '')}.</p><p>Only one small matrix is needed at a time, so memory and time both drop, but the candidate set alone does not show that identification quality is the same; one mode can produce slightly offset duplicates on different pairs, which have to be merged.</p>`),
      th: t('<p>论文中 SSI-PW-v2 在第一阶附近给出过重复候选。论文实测：内存 81,932 B → 14,228 B（约低 82.6%），时间 5,583.5 ms → 3,378.5 ms。</p>', '<p>In the thesis SSI-PW-v2 produced duplicate candidates near the first mode. Thesis measurements: memory 81,932 B → 14,228 B (about 82.6% lower), time 5,583.5 ms → 3,378.5 ms.</p>'),
      dims: t('10 对 × 24 × 24|顺序处理', '10 pairs × 24 × 24|sequential'),
      note: t('论文的原始资源基准用的是另一种含零时滞的滞后构造，与本页的正时滞公式不同；资源数据不代表 v2 实现。', 'The thesis resource benchmark used a different lag construction that includes lag zero, not the positive-lag formula on this page; the resource figures do not represent the v2 implementation.'),
      build: (V, D) => V.mini(D.PW.runs.map(r => r.T), { name: 'T', labels: PN }) }
  ],
  results: D => D.ok,
  extra: D => t(`SSI-PW 聚类：${clus(D, ' 条')}`, `SSI-PW clusters: ${clus(D, '')}`)
};
}
