{
const { K, N, t } = TSID;
window.TSID_M = {
  key: 'fdd', bench: ['FDD'], glance: 'FDD',
  facts: {
    thesis: [['ω, φ', t('输出：频率与振型', 'Output: frequencies and mode shapes')], ['310.7 ms', t('ESP32-S3 上 60 s 回放', '60-s replay on the ESP32-S3')], ['405,564 B', t('采样增量峰值（PSRAM 307,208 B）', 'Sampled peak (307,208 B in PSRAM)')], [t('O(n²) / 谱线', 'O(n²) per line'), t('幂迭代替代完整 SVD', 'Power iteration instead of full SVD')]],
    web: [['ω, φ', t('输出：频率与振型', 'Output: frequencies and mode shapes')], ['5 × 5 × 1025', t('每条谱线一个互谱矩阵', 'One CPSD matrix per spectral line')], ['σ₁(f)', t('CMIF 曲线给出频率', 'The CMIF curve gives frequencies')], [t('O(n²) / 谱线', 'O(n²) per line'), t('幂迭代只求主成分', 'Power iteration for the dominant pair')]]
  },
  compute(D) {
    const F = D.fdd(), g = D.cpsd(); let kb = F.pk[2].k, bd = 9;
    for (let k = F.pk[2].k + 4; k < F.pk[3].k - 4; k++) { const d = Math.abs(F.s2[k] / F.s1[k] - .6); if (d < bd) { bd = d; kb = k; } }
    const hist = []; N.powIt(Array.from(g.Gr.subarray(kb * 25, kb * 25 + 25)), Array.from(g.Gi.subarray(kb * 25, kb * 25 + 25)), 12, [1, 0, 0, 0, 0], hist);
    return { F, kb, hist, ratio: F.s2[kb] / F.s1[kb], G: D.gabs(kb), cube: D.cube(8) };
  },
  overview: {
    tex: '\\hat{\\mathbf G}_{yy}(f_k)=\\mathbf U_k\\boldsymbol\\Sigma_k\\mathbf U_k^{\\mathsf H}\\ \\Rightarrow\\ \\sigma_1(f_k),\\ \\mathbf u_1(f_k)',
    html: t('<p>FDD 在 PP 的基础上保留了全部互谱：五个通道两两之间的复数谱构成每条谱线上的 Hermitian 矩阵。对每个矩阵取主奇异值和主奇异向量，前者随频率连成 CMIF 曲线，在峰处读频率；后者在峰处就是振型的估计。</p><p>这里用幂迭代只求主成分，避免在 1025 条谱线上各做一次完整 SVD。</p>',
      '<p>FDD keeps what PP throws away: the complex cross-spectra between every pair of channels form a Hermitian matrix at each spectral line. Its dominant singular value, traced across frequency, is the CMIF curve whose peaks give the frequencies; the dominant singular vector at a peak is the mode-shape estimate.</p><p>Power iteration extracts only the dominant pair, which avoids a full SVD on each of the 1,025 lines.</p>'),
    dims: t('输入 5 × 3000|中间 5 × 5 × 1025|输出 4 组 (f, φ)', 'Input 5 × 3000|Middle 5 × 5 × 1025|Output 4 × (f, φ)')
  },
  steps: [
    { name: t('原始加速度响应', 'Raw acceleration response'), flow: 'y: 5 × 3000',
      tex: '\\mathbf y[t]\\in\\mathbb R^{5},\\qquad t=0,\\dots,2999',
      html: t('<p>五个测点的同步加速度。与 PP 不同，FDD 要用通道之间的相位，所以各通道必须时间对齐：时间偏差 $\\Delta t$ 在频率 $f$ 处造成 $360^\\circ f\\Delta t$ 的相位误差，例如 20 Hz 时 1 ms 就是 7.2°。</p>',
        '<p>Synchronised accelerations at five sensors. Unlike PP, FDD uses the phase between channels, so the channels must be time-aligned: an offset $\\Delta t$ causes a phase error of $360^\\circ f\\Delta t$ at frequency $f$, for example 7.2° at 20 Hz for 1 ms.</p>'),
      dims: t('5 通道|50 Hz|60 s', '5 channels|50 Hz|60 s'),
      note: t('本回放中五个通道已对齐并预载在一块板上；分布式节点的同步与传输成本不在 310.7 ms 内。', 'In this replay the five channels were already aligned and preloaded on one board; synchronisation and transfer across distributed nodes are outside the 310.7 ms.'),
      build: (V, D) => V.signals(D.Y, { win: [...Array(10)].map((_, s) => [s * 256, 512]) }) },
    { name: t('Welch 分段加窗', 'Welch segmentation and windowing'), flow: t('10 段 × 512', '10 segments × 512'),
      tex: 'x_{c,s}[n]=w[n]\\,y_c[sH+n],\\quad L=512,\\ H=256',
      html: t('<p>与 PP 相同的分段：每通道 10 段 512 点 Hann 窗，重叠 50%，补零到 2048 点做 FFT。图中为测点 1 的 10 个加窗段。</p>',
        '<p>The same segmentation as PP: 10 segments of 512 Hann-windowed samples per channel, 50% overlap, zero-padded to a 2,048-point FFT. The plate shows the 10 windowed segments of sensor 1.</p>'),
      dims: t('每通道 10 段|固有分辨率 0.0977 Hz|网格 0.0244 Hz', '10 segments per channel|0.0977 Hz resolution|0.0244 Hz grid'),
      build: (V, D) => V.segments(D.Y[0]) },
    { name: t('互谱密度矩阵', 'Cross-spectral density matrix'), flow: 'Ĝ: 5 × 5 × 1025',
      tex: '\\hat{\\mathbf G}_{yy}(f_k)=\\frac{1}{KF_sU}\\sum_{s=1}^{K}\\mathbf X_s(f_k)\\,\\mathbf X_s(f_k)^{\\mathsf H}\\in\\mathbb C^{5\\times5}',
      html: t('<p>每条谱线上，把 5 个通道的 FFT 系数排成向量 $\\mathbf X_s$，外积 $\\mathbf X_s\\mathbf X_s^{\\mathsf H}$ 在 10 段上平均。对角元是自谱，非对角元是两通道的复数互谱，相位记录了两点之间的相对运动。矩阵满足 $\\hat G_{ji}=\\overline{\\hat G_{ij}}$。</p><p>只用一段时外积永远是秩 1，平均之后才是互谱密度的估计。立方体沿频率轴每 8 条谱线画一层 $|\\hat G_{ij}|$，共振处整层变亮；粉色平面演示逐谱线扫描。</p>',
        '<p>At each spectral line the five FFT coefficients form a vector $\\mathbf X_s$; the outer product $\\mathbf X_s\\mathbf X_s^{\\mathsf H}$ is averaged over the 10 segments. Diagonal entries are autospectra; off-diagonal entries are complex cross-spectra whose phase records the relative motion of two points. The matrix satisfies $\\hat G_{ji}=\\overline{\\hat G_{ij}}$.</p><p>With a single segment the outer product is always rank one; only the average estimates the cross-spectral density. The cube draws $|\\hat G_{ij}|$ every 8th line along frequency, so whole slices light up at resonances; the pink plane sweeps line by line.</p>'),
      dims: t('1025 个 5 × 5 复矩阵|Hermitian 半正定|对角 = 自谱', '1,025 complex 5 × 5 matrices|Hermitian, positive semidefinite|Diagonal = autospectra'),
      note: t('频域方法的主要内存开销在完整互谱矩阵：FDD 采样峰值 405,564 B，其中 PSRAM 307,208 B。', 'The full CPSD array dominates memory: FDD peaks at 405,564 B, of which 307,208 B in PSRAM.'),
      build: (V, D) => V.cube(D.cube, { log: true, range: 45, scan: t('逐谱线分解', 'line-by-line decomposition'), xl: t('频率 0 → 25 Hz', 'Frequency 0 → 25 Hz'), yl: t('行 i', 'row i'), zl: t('列 j', 'column j'), tip: (s, i, j, v) => `|Ĝ${i + 1}${j + 1}(${(s * 8 * K.DF).toFixed(2)} Hz)| = ${v.toExponential(2)}` }) },
    { name: t('幂迭代求主奇异对', 'Power iteration for the dominant pair'), flow: t('每谱线 σ₁, u₁', 'σ₁, u₁ per line'),
      tex: '\\mathbf v^{(t+1)}=\\frac{\\hat{\\mathbf G}\\,\\mathbf v^{(t)}}{\\lVert\\hat{\\mathbf G}\\,\\mathbf v^{(t)}\\rVert},\\qquad \\sigma_1\\approx\\lVert\\hat{\\mathbf G}\\,\\mathbf v^{(t)}\\rVert',
      html: D => t(`<p>$\\hat{\\mathbf G}$ 是 Hermitian 半正定矩阵，奇异向量就是特征向量。反复左乘并归一化，误差每次按 $\\sigma_2/\\sigma_1$ 收缩，只需矩阵向量乘：每谱线代价从完整 SVD 的 $O(n^3)$ 降到每次迭代 $O(n^2)$。</p><p>演示取 ${(D.kb * K.DF).toFixed(2)} Hz（第 3、4 阶之间），此处 $\\sigma_2/\\sigma_1 = ${D.ratio.toFixed(2)}$，从 $\\mathbf v^{(0)}=\\mathbf e_1$ 出发能看到逐步收敛。在共振峰上 $\\sigma_2/\\sigma_1$ 很小，一两次迭代即可。左侧是该谱线的 $|\\hat{\\mathbf G}|$，右侧粉色柱为 $|v_i^{(t)}|$。</p>`,
        `<p>$\\hat{\\mathbf G}$ is Hermitian positive semidefinite, so its singular vectors are its eigenvectors. Multiply and renormalise repeatedly; the error shrinks by $\\sigma_2/\\sigma_1$ each time and only matrix-vector products are needed, so the cost per line drops from $O(n^3)$ for a full SVD to $O(n^2)$ per iteration.</p><p>The demo uses ${(D.kb * K.DF).toFixed(2)} Hz (between modes 3 and 4), where $\\sigma_2/\\sigma_1 = ${D.ratio.toFixed(2)}$, starting from $\\mathbf v^{(0)}=\\mathbf e_1$ so the convergence is visible. On a resonance peak $\\sigma_2/\\sigma_1$ is tiny and one or two iterations suffice. Left: $|\\hat{\\mathbf G}|$ at that line; right, pink: $|v_i^{(t)}|$.</p>`),
      dims: t('5 × 5 矩阵向量乘|每谱线 40 次（演示）|1025 条谱线', '5 × 5 matrix-vector products|40 iterations per line (demo)|1,025 lines'),
      note: t('论文：每谱线用幂迭代，完整 Jacobi SVD 只留给 ERA 和 SSI。', 'Thesis: power iteration per line; the full Jacobi SVD is reserved for ERA and SSI.'),
      build: (V, D) => V.powIt(D.G, D.hist, { label: `|Ĝ| @ ${(D.kb * K.DF).toFixed(2)} Hz` }) },
    { name: t('CMIF 奇异值谱', 'CMIF singular-value spectrum'), flow: 'σ₁(f), σ₂(f)',
      tex: '\\mathrm{CMIF}(f_k)=\\sigma_1(f_k)\\ \\ge\\ \\sigma_2(f_k)\\ \\ge\\cdots',
      html: t('<p>把每条谱线的 $\\sigma_1$ 连起来就是 CMIF（复模态指示函数）。前方白色为 $\\sigma_1$，后方淡色为对 $\\sigma_1$ 做收缩后再次幂迭代得到的 $\\sigma_2$。若两阶模态频率很近，$\\sigma_2$ 也会在同一处出峰；本记录各阶分得较开，$\\sigma_2$ 平坦。</p>',
        '<p>Joining $\\sigma_1$ across all lines gives the CMIF (complex mode indicator function). White in front: $\\sigma_1$; faint behind: $\\sigma_2$, from a second power iteration after deflating $\\sigma_1$. Two closely spaced modes would make $\\sigma_2$ peak at the same place; here the modes are well separated and $\\sigma_2$ stays flat.</p>'),
      dims: t('1025 × 2 奇异值|dB 纵轴', '1,025 × 2 singular values|dB axis'),
      build: (V, D) => V.spectra([{ y: D.F.s2, z: -1.6, op: .1, label: 'σ₂' }, { y: D.F.s1, z: 1.6, color: 0xffffff, op: .35, label: 'σ₁' }], { D: 3.2 }) },
    { name: t('峰值与主奇异向量', 'Peaks and dominant vectors'), flow: t('4 个 (f̂, u₁)', '4 × (f̂, u₁)'),
      tex: '\\hat f_r=\\operatorname{peak}_4\\,\\sigma_1(f_k),\\qquad \\hat{\\boldsymbol\\phi}_r=\\mathbf u_1(\\hat f_r)',
      html: t('<p>在 $\\sigma_1$（dB）上用与 PP 相同的突出度规则取四个峰。峰处的 $\\mathbf u_1$ 是复向量，先乘 $e^{-j\\theta}$ 让最大分量变成正实数，再取实部并按最大值归一，就是振型估计。</p>',
        '<p>Pick four peaks on $\\sigma_1$ (dB) with the same prominence rule as PP. At each peak $\\mathbf u_1$ is complex: multiply by $e^{-j\\theta}$ so that its largest entry is real and positive, take the real part and normalise by the maximum to get the mode shape.</p>'),
      dims: t('返回 4 个频率|每个附 5 维振型', '4 frequencies|each with a 5-entry shape'),
      build: (V, D) => V.spectra([{ y: D.F.s1, color: 0xffffff, op: .35 }], { D: 0, bz: 2.4, beams: D.F.pk.map(p => ({ f: p.f, label: p.f.toFixed(3) + ' Hz' })) }) },
    { name: t('振型', 'Mode shapes'), flow: 'φ: 5 × 4',
      tex: '\\hat{\\boldsymbol\\phi}_r=\\Re\\big(e^{-j\\theta_r}\\mathbf u_1(\\hat f_r)\\big)\\,/\\,\\max_i|\\cdot|',
      html: t('<p>每座五层框架对应一阶模态，五块楼板就是五个测点，位移按振型幅值放大显示。与合成振型的 MAC 列在下方结果表。</p>',
        '<p>Each five-storey frame is one mode; the five floors are the five sensors, displaced by the (exaggerated) mode shape. The MAC against the synthetic shapes is in the results table below.</p>'),
      dims: t('4 阶 × 5 测点', '4 modes × 5 sensors'),
      build: (V, D) => V.building(D.F.modes.map(m => ({ phi: m.phi, label: m.f.toFixed(2) + ' Hz' }))) }
  ],
  results: D => D.F.modes
};
}
