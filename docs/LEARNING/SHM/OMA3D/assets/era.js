{
const { K, N, t } = TSID;
const PN = K.PAIRS.map(([a, b]) => `${a + 1}–${b + 1}`);
const zh = () => TSID.lang === 'zh';
const clus = (D, unit) => D.PW.clusters.map(c => c.f.toFixed(3) + (zh() ? ' Hz（' + c.n + unit[0] + '）' : ' Hz (' + c.n + unit[1] + ')')).join(zh() ? '，' : ', ');
window.TSID_M = {
  key: 'era', bench: ['ERA', 'ERA-PW'], glance: 'ERA',
  facts: {
    thesis: [['ω, φ, ζ', t('输出：频率、振型与阻尼', 'Output: frequencies, shapes and damping')], ['2,075.9 ms', t('ESP32-S3 上 60 s 回放（完整）', '60-s replay on the ESP32-S3 (full)')], ['48,120 B', t('采样峰值；成对变体 14,144 B', 'Sampled peak; pairwise variant 14,144 B')], ['75 × 50', t('Hankel，p = 15, q = 10', 'Hankel, p = 15, q = 10')]],
    web: [['ω, φ, ζ', t('输出：频率、振型与阻尼', 'Output: frequencies, shapes and damping')], ['75 × 50', t('Hankel，p = 15, q = 10', 'Hankel, p = 15, q = 10')], ['SVD', t('奇异值决定模型阶次', 'Singular values set the model order')], ['eig(A_s)', t('极点给出频率与阻尼', 'Poles give frequency and damping')]]
  },
  compute(D) { const E = N.era(D.Y, [0, 1, 2, 3, 4], 15, 10, 10), PW = N.pairwise(ch => N.era(D.Y, ch, 12, 8, 8)); return { E, PW, ok: E.poles.filter(p => p.ok), spur: E.poles.filter(p => !p.ok && p.l.i > 0) }; },
  overview: {
    tex: '\\mathbf R[\\ell]\\to\\mathbf H_0,\\mathbf H_1\\xrightarrow{\\mathrm{SVD}}\\mathbf A_s=\\boldsymbol\\Sigma_n^{-1/2}\\mathbf U_n^{\\mathsf T}\\mathbf H_1\\mathbf V_n\\boldsymbol\\Sigma_n^{-1/2}\\xrightarrow{\\mathrm{eig}}(\\omega_i,\\zeta_i,\\boldsymbol\\phi_i)',
    html: t('<p>NExT–ERA 以全部五个通道为参考。相关函数块 $\\mathbf R[\\ell]$ 在白噪声假设下相当于脉冲响应（Markov 参数），按时滞排成 Hankel 矩阵后可分解为可观矩阵乘可控矩阵。SVD 截断给出最小实现，再由错开一个时滞的 $\\mathbf H_1$ 解出状态矩阵 $\\mathbf A_s$。</p><p>最后一步展示成对变体 ERA-PW：把一个大问题拆成若干两通道小问题。</p>',
      '<p>NExT–ERA uses all five channels as references. Under white-noise excitation the correlation blocks $\\mathbf R[\\ell]$ behave like impulse responses (Markov parameters); arranged by lag into a Hankel matrix they factor into an observability matrix times a controllability matrix. A truncated SVD gives a minimal realisation, and the one-lag-shifted $\\mathbf H_1$ then yields the state matrix $\\mathbf A_s$.</p><p>The last step shows the pairwise variant ERA-PW, which splits one large problem into several two-channel ones.</p>'),
    th: t('<p>SVD 和特征值都经过 TinyMath，是论文中说明 MCU 数值负担的典型例子。</p>', '<p>Both the SVD and the eigenvalues go through TinyMath; ERA is the thesis\'s main example of the numerical load on an MCU.</p>'),
    dims: t('输入 5 × 3000|H₀, H₁：75 × 50|A_s：10 × 10', 'Input 5 × 3000|H₀, H₁: 75 × 50|A_s: 10 × 10')
  },
  steps: [
    { name: t('原始加速度响应', 'Raw acceleration response'), flow: 'y: 5 × 3000',
      tex: '\\mathbf y[t]\\in\\mathbb R^{5},\\qquad t=0,\\dots,2999',
      html: t('<p>五通道同步输入。全通道 ERA 需要五个通道在同一计算位置并且时间对齐。</p>', '<p>Synchronised five-channel input. Full-channel ERA needs all five channels in one place and time-aligned.</p>'),
      dims: t('5 通道|50 Hz|60 s', '5 channels|50 Hz|60 s'),
      build: (V, D) => V.signals(D.Y) },
    { name: t('NExT 相关块', 'NExT correlation blocks'), flow: 'R: 5 × 5 × 26',
      tex: '\\mathbf R[\\ell]_{ij}=\\frac{1}{N}\\sum_{t=0}^{N-1-\\ell}y_i[t+\\ell]\\,y_j[t],\\qquad \\ell=0,\\dots,25',
      html: t('<p>每个时滞一个 5 × 5 块：行 $i$ 是输出通道，列 $j$ 是参考通道。沿时滞方向，每个元素都是一条衰减振荡。蓝色为正值，粉色为负值，高度和亮度表示幅值。</p><p>Hankel 只用到 $\\ell = 1 \\ldots 25$，$\\ell=0$ 含测量噪声方差，不进入矩阵。</p>',
        '<p>One 5 × 5 block per lag: row $i$ is the output channel, column $j$ the reference. Along the lag axis every entry is a decaying oscillation. Blue is positive, pink negative; height and brightness show magnitude.</p><p>The Hankel uses only $\\ell = 1 \\ldots 25$: $\\ell=0$ contains the measurement-noise variance and is left out.</p>'),
      dims: t('26 个 5 × 5 块|全参考', '26 blocks of 5 × 5|all references'),
      build: (V, D) => V.cube(D.E.R, { signed: true, sp: .8, xl: t('时滞 ℓ = 0 → 25', 'Lag ℓ = 0 → 25'), yl: t('输出 i', 'output i'), zl: t('参考 j', 'reference j'), tip: (s, i, j, v) => `R${i + 1}${j + 1}[${s}] = ${v.toExponential(2)}` }) },
    { name: t('Hankel 矩阵 H₀, H₁', 'Hankel matrices H₀, H₁'), flow: '2 × (75 × 50)',
      tex: '(\\mathbf H_0)_{ab}=\\mathbf R[a+b+1],\\qquad (\\mathbf H_1)_{ab}=\\mathbf R[a+b+2],\\qquad a<15,\\ b<10',
      html: t('<p>块行 $a$ 与块列 $b$ 处放入时滞 $a+b+1$ 的 5 × 5 块，得到 15 × 10 块的 $\\mathbf H_0$（75 × 50），$\\mathbf H_1$ 整体晚一个时滞。白色高亮正在播放的同一时滞块：在 $\\mathbf H_0$ 和 $\\mathbf H_1$ 中都沿反对角线出现，$\\mathbf H_1$ 中错开一格。细线是块边界。</p><p>块行数 $p$ 和块列数 $q$ 决定了能容纳的最高阶次，也决定了矩阵大小和 SVD 成本。</p>',
        '<p>Block row $a$, block column $b$ holds the 5 × 5 block at lag $a+b+1$, giving a 15 × 10-block $\\mathbf H_0$ (75 × 50); $\\mathbf H_1$ is one lag later. White highlights one lag block as it plays: it runs along an anti-diagonal in both $\\mathbf H_0$ and $\\mathbf H_1$, shifted by one block in $\\mathbf H_1$. Thin lines are block borders.</p><p>The numbers of block rows $p$ and block columns $q$ cap the highest order that fits and set the matrix size and the SVD cost.</p>'),
      dims: t('75 × 50 × 2|p = 15, q = 10', '75 × 50 × 2|p = 15, q = 10'),
      note: t('论文离线扫描 p = q = 10–50：四阶模态始终保留，单个 float32 稠密矩阵的估算存储从 10,000 B 增至 250,000 B。', 'Thesis offline sweep p = q = 10–50: all four modes are kept throughout, while the estimated storage of one dense float32 matrix grows from 10,000 B to 250,000 B.'),
      build: (V, D) => V.comp(
        [V.matrix(D.E.H0, { w: 4.6, d: 7.2, h: 1.6, signed: true, block: [5, 5], name: 'H₀', label: 'H₀ = R[a+b+1]', lag: (i, j) => Math.floor(i / 5) + Math.floor(j / 5) + 1, lags: [...Array(25).keys()].map(x => x + 1), lagLabel: l => TSID.tr(t(`高亮 R[${l}]`, `highlight R[${l}]`)) }), -2.5, 0, 0],
        [V.matrix(D.E.H1, { w: 4.6, d: 7.2, h: 1.6, signed: true, block: [5, 5], name: 'H₁', label: 'H₁ = R[a+b+2]', lag: (i, j) => Math.floor(i / 5) + Math.floor(j / 5) + 2, lags: [...Array(25).keys()].map(x => x + 1) }), 2.5, 0, 0]) },
    { name: t('SVD 与阶次截断', 'SVD and order truncation'), flow: D => `Σ: 50 → n = ${D.E.n}`,
      tex: '\\mathbf H_0=\\mathbf U\\boldsymbol\\Sigma\\mathbf V^{\\mathsf T},\\quad \\mathbf O_n=\\mathbf U_n\\boldsymbol\\Sigma_n^{1/2},\\quad \\mathbf C_n=\\boldsymbol\\Sigma_n^{1/2}\\mathbf V_n^{\\mathsf T}',
      html: D => t(`<p>50 个奇异值按对数高度排列。每阶模态占一对奇异值，物理模态对应的几个明显高于噪声平台。阶次规则：数出大于 $0.002\\sigma_1$ 的奇异值，向下取偶数（至少 2），再以可用维度、两倍请求模态数和上限封顶。这里得到 $n = ${D.E.n}$。</p><p>${D.E.n > 8 ? '阶次大于两倍物理模态数时，多出的状态会拟合噪声，形成虚假极点，需要靠后面的频率和阻尼门限剔除。' : '阶次正好等于两倍物理模态数。'}阶次太低会漏掉模态，太高会引入虚假极点，实际应用中常用稳定图在多个阶次上检查。</p>`,
        `<p>The 50 singular values on a log height scale. Each mode takes a pair, and the physical ones stand clearly above the noise floor. Order rule: count the singular values above $0.002\\sigma_1$, round down to even (at least 2), then cap by the available dimension, twice the requested number of modes and a fixed limit. Here $n = ${D.E.n}$.</p><p>${D.E.n > 8 ? 'When the order exceeds twice the number of physical modes the extra states fit noise and create spurious poles, which the frequency and damping gates later have to remove. ' : 'The order equals exactly twice the number of physical modes. '}Too low an order misses modes; too high adds spurious poles. In practice a stabilisation diagram checks the poles over many orders.</p>`),
      th: D => t(`<p>n = ${D.E.n} 与论文 60 s 回放一致。</p>`, `<p>n = ${D.E.n} matches the thesis 60-s replay.</p>`),
      dims: D => t(`σ₁ = ${D.E.sv.S[0].toFixed(2)}|阈值 0.002σ₁|n = ${D.E.n}`, `σ₁ = ${D.E.sv.S[0].toFixed(2)}|threshold 0.002σ₁|n = ${D.E.n}`),
      note: t('论文离线扫描：阶次 4、6 只保留两、三阶；阶次 8 首次匹配全部四个参考频率；阶次 30 时带内正阻尼极点达 23 个。', 'Thesis offline sweep: orders 4 and 6 keep only two and three modes; order 8 is the first to match all four reference frequencies; at order 30 there are 23 in-band positive-damping poles.'),
      build: (V, D) => V.bars(D.E.sv.S, { keep: D.E.n, thr: .002 * D.E.sv.S[0], thrLabel: '0.002 σ₁' }) },
    { name: t('平衡实现 A_s', 'Balanced realisation A_s'), flow: D => `A_s: ${D.E.n} × ${D.E.n}`,
      tex: '\\mathbf H_1=\\mathbf O\\mathbf A_s\\mathbf C\\ \\Rightarrow\\ \\mathbf A_s=\\boldsymbol\\Sigma_n^{-1/2}\\mathbf U_n^{\\mathsf T}\\mathbf H_1\\mathbf V_n\\boldsymbol\\Sigma_n^{-1/2}',
      html: t('<p>$\\mathbf H_1$ 比 $\\mathbf H_0$ 多乘了一次状态转移，所以用 $\\mathbf H_0$ 的奇异向量左右投影 $\\mathbf H_1$，再按 $\\boldsymbol\\Sigma_n^{-1/2}$ 两侧缩放即可解出 $\\mathbf A_s$。平衡实现让可观与可控两侧的尺度一致。图中是 $n\\times n$ 的 $\\mathbf A_s$，近似成 2 × 2 旋转块的结构。</p>',
        '<p>$\\mathbf H_1$ carries one more state transition than $\\mathbf H_0$, so projecting $\\mathbf H_1$ onto the singular vectors of $\\mathbf H_0$ on both sides and scaling by $\\boldsymbol\\Sigma_n^{-1/2}$ recovers $\\mathbf A_s$. The balanced realisation puts the observable and controllable sides on the same scale. The plate shows the $n\\times n$ $\\mathbf A_s$, close to a structure of 2 × 2 rotation blocks.</p>'),
      dims: D => t(`${D.E.n} × ${D.E.n} 实矩阵|C_y：5 × ${D.E.n}`, `${D.E.n} × ${D.E.n} real matrix|C_y: 5 × ${D.E.n}`),
      build: (V, D) => V.matrix(D.E.A, { w: 6, d: 6, h: 2.4, signed: true, lin: true, name: 'A_s', label: 'A_s' }) },
    { name: t('特征值与极点', 'Eigenvalues and poles'), flow: 'λᵢ → (ω, ζ)',
      tex: 's_i=\\frac{\\ln\\lambda_i}{\\Delta t},\\qquad \\omega_i=|s_i|,\\qquad \\zeta_i=-\\frac{\\Re s_i}{|s_i|}',
      html: D => t(`<p>$\\mathbf A_s$ 的特征值是离散时间极点 $\\lambda_i=e^{s_i\\Delta t}$。物理模态贴近单位圆（阻尼小），角度对应频率。粉色为 0.5–24.5 Hz 内、阻尼 0–10% 的极点。</p>${D.spur.length ? `<p>另有 ${D.spur.map(p => p.f.toFixed(2) + ' Hz，ζ ' + (p.z * 100).toFixed(0) + '%').join('；')} 离圆较远、柱子很高，是截断阶次多出来的虚假极点，被阻尼门限剔除。</p>` : ''}`,
        `<p>The eigenvalues of $\\mathbf A_s$ are discrete-time poles $\\lambda_i=e^{s_i\\Delta t}$. Physical modes sit close to the unit circle (light damping), and the angle gives the frequency. Pink: poles within 0.5–24.5 Hz with 0–10% damping.</p>${D.spur.length ? `<p>The remaining ${D.spur.map(p => p.f.toFixed(2) + ' Hz, ζ ' + (p.z * 100).toFixed(0) + '%').join('; ')} lies far from the circle with a tall bar: a spurious pole from the extra order, removed by the damping gate.</p>` : ''}`),
      dims: D => t(`${D.E.n} 个极点|${D.ok.length} 个通过门限`, `${D.E.n} poles|${D.ok.length} pass the gates`),
      note: t('固件经 TinyMath 求特征值：Hessenberg 化后做移位 QR 迭代（float32）。', 'The firmware computes eigenvalues through TinyMath: Hessenberg reduction, then shifted QR (float32).'),
      build: (V, D) => V.zplane(D.E.poles) },
    { name: t('振型', 'Mode shapes'), flow: 'φ = C_y v',
      tex: '\\boldsymbol\\phi_i=\\mathbf C_y\\mathbf v_i,\\qquad \\mathbf C_y=\\mathbf O_n[1{:}5,\\,:]',
      html: t('<p>$\\mathbf v_i$ 是 $\\mathbf A_s$ 的右特征向量，乘上可观矩阵的前五行（输出矩阵）就回到五个测点的振型。复振型旋转到最大分量为实数后取实部显示。</p>',
        '<p>$\\mathbf v_i$ is a right eigenvector of $\\mathbf A_s$; multiplying by the first five rows of the observability matrix (the output matrix) maps it back to the five sensors. The complex shape is rotated so that its largest entry is real, and its real part is drawn.</p>'),
      dims: D => t(`${D.ok.length} 阶 × 5 测点`, `${D.ok.length} modes × 5 sensors`),
      build: (V, D) => V.building(D.ok.map(p => ({ phi: p.phi, label: `${p.f.toFixed(2)} Hz  ζ ${(p.z * 100).toFixed(1)}%` }))) },
    { name: t('成对变体 ERA-PW', 'Pairwise variant ERA-PW'), flow: '10 × (24 × 16)',
      tex: '\\binom{5}{2}=10,\\qquad \\mathbf H_0^{(ab)}\\in\\mathbb R^{24\\times16}\\ \\ (p=12,\\ q=8)',
      html: D => t(`<p>把一个 75 × 50 问题换成 10 个两通道子问题，依次处理（图中升起的是当前这一对）。每对只保留两个通道的空间信息，单对阶次上限取 8。10 对共给出 ${D.PW.cands.length} 条带内候选，按与 ITD 相同的 7% 规则聚类得到：${clus(D, [' 条', ''])}。</p><p>每次只需一个小矩阵，内存峰值大幅下降；代价是单对的空间信息少，通道对的数量随通道数平方增长。这是资源与信息的取舍，而不是普遍更优。</p>`,
        `<p>One 75 × 50 problem becomes 10 two-channel sub-problems handled in turn (the raised one is the current pair). Each pair keeps only two channels of spatial information; the per-pair order is capped at 8. The 10 pairs give ${D.PW.cands.length} in-band candidates, clustered by the same 7% rule as ITD: ${clus(D, ['', ''])}.</p><p>Only one small matrix is needed at a time, so peak memory drops sharply; the price is less spatial information per pair and a pair count that grows with the square of the channel count. It is a trade between resources and information, not a general improvement.</p>`),
      th: t('<p>论文实测：内存从 48,120 B 降到 14,144 B（约低 70.6%），时间 2,121.1 ms 对 2,075.9 ms，略慢。</p>', '<p>Thesis measurements: memory falls from 48,120 B to 14,144 B (about 70.6% lower); time is 2,121.1 ms against 2,075.9 ms, slightly slower.</p>'),
      dims: t('10 对 × 24 × 16|顺序处理', '10 pairs × 24 × 16|sequential'),
      note: t('对数随通道数平方增长，论文建议只在小型 WSN 簇内使用成对分解。', 'The pair count grows with the square of the channel count; the thesis recommends pairwise decomposition only within small WSN clusters.'),
      build: (V, D) => V.mini(D.PW.runs.map(r => r.H0), { name: 'H₀', labels: PN }) }
  ],
  results: D => D.ok,
  extra: D => t(`ERA-PW 聚类：${clus(D, [' 条', ''])}`, `ERA-PW clusters: ${clus(D, ['', ''])}`)
};
}
