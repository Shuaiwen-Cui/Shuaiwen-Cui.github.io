{
const { K, N, t } = TSID;
window.TSID_M = {
  key: 'pp', bench: ['PP'], glance: 'PP',
  facts: {
    thesis: [['ω', t('输出：候选固有频率', 'Output: candidate natural frequencies')], ['244.7 ms', t('ESP32-S3 上 60 s 回放', '60-s replay on the ESP32-S3')], ['61,460 B', t('采样增量峰值内存', 'Sampled incremental peak memory')], [t('5 条谱 → 1 条', '5 spectra → 1'), t('只用自谱，丢弃相位', 'Autospectra only, phase discarded')]],
    web: [['ω', t('输出：固有频率', 'Output: natural frequencies')], [t('5 条谱 → 1 条', '5 spectra → 1'), t('只用自谱，丢弃相位', 'Autospectra only, phase discarded')], [t('FFT + 平均', 'FFT + averaging'), t('没有矩阵分解', 'No matrix decomposition')], [t('最低', 'Lowest'), t('计算成本', 'Computational cost')]]
  },
  compute(D) {
    const g = D.cpsd(), auto = [0, 1, 2, 3, 4].map(c => Float64Array.from({ length: K.NB }, (_, k) => g.Gr[k * 25 + c * 6]));
    const avg = Float64Array.from({ length: K.NB }, (_, k) => auto.reduce((s, a) => s + a[k], 0) / 5);
    return { auto, avg, pk: N.peaks(Array.from(avg, v => 10 * Math.log10(v)), 4) };
  },
  overview: {
    tex: '\\hat f_r=\\operatorname{peak}_{4}\\Big[\\tfrac{1}{5}\\textstyle\\sum_{c=1}^{5}\\hat G_{cc}(f_k)\\Big]',
    html: t('<p>PP 把每个测点的 Welch 自谱平均成一条曲线，在 1–24 Hz 内按突出度取最高的四个局部极大值。全流程只有 FFT、求模平方和比较运算，没有矩阵分解。</p><p>场景中每块平台是一个计算步骤，粒子沿管道把上一步的输出送进下一步。点击右侧步骤或用左右方向键逐步查看。</p>',
      '<p>PP averages the Welch autospectra of all sensors into one curve and returns the four most prominent local maxima between 1 and 24 Hz. The whole pipeline is FFTs, squared magnitudes and comparisons, with no matrix decomposition.</p><p>Each plate in the scene is one computation step; particles carry the output of one step into the next. Click a step on the right, or use the arrow keys, to walk through it.</p>'),
    dims: t('输入 5 × 3000|输出 4 个频率', 'Input 5 × 3000|Output 4 frequencies')
  },
  steps: [
    { name: t('原始加速度响应', 'Raw acceleration response'), flow: 'y: 5 × 3000',
      tex: '\\mathbf y[t]=\\big(y_1[t],\\dots,y_5[t]\\big)^{\\mathsf T},\\qquad t=0,\\dots,2999',
      html: t('<p>五个测点同步记录的加速度，已去均值。PP 只用每个通道自身的谱，不需要通道之间的相位，所以通道间的时间偏差不影响它。</p><p>粉色窗口演示 Welch 分段在时间轴上依次滑过的位置。</p>',
        '<p>Synchronised accelerations at five sensors, mean removed. PP uses each channel\'s own spectrum only and never needs the phase between channels, so a time offset between channels does not affect it.</p><p>The pink window shows where the Welch segments sit as it slides along the time axis.</p>'),
      dims: t('5 通道|3000 点|50 Hz|60 s', '5 channels|3,000 samples|50 Hz|60 s'),
      note: t('输入数组已在板上就绪；采集、同步和无线传输不计入 244.7 ms。', 'The input array is already on the board; sensing, synchronisation and wireless transfer are outside the 244.7 ms.'),
      build: (V, D) => V.signals(D.Y, { win: [...Array(10)].map((_, s) => [s * 256, 512]) }) },
    { name: t('Welch 分段加窗', 'Welch segmentation and windowing'), flow: t('10 段 × 512 点', '10 segments × 512'),
      tex: 'x_{c,s}[n]=w[n]\\,y_c[sH+n],\\quad w[n]=\\tfrac12-\\tfrac12\\cos\\tfrac{2\\pi n}{L-1},\\quad L=512,\\ H=256',
      html: t('<p>3000 点切成 10 段，每段 512 点（10.24 s），相邻段重叠一半，每段乘 Hann 窗压低泄漏。图中是测点 1 的 10 个加窗段，后方粉色曲线是窗函数本身。</p><p>段数决定平均次数（方差），段长决定固有分辨率 $F_s/L = 0.0977$ Hz（偏差）。后面补零只会让网格更密，不会提高物理分辨率。</p>',
        '<p>The 3,000 samples are cut into 10 segments of 512 samples (10.24 s), each overlapping its neighbour by half and multiplied by a Hann window to reduce leakage. The plate shows the 10 windowed segments of sensor 1; the pink curve at the back is the window itself.</p><p>The number of segments sets how many spectra are averaged (variance); the segment length sets the intrinsic resolution $F_s/L = 0.0977$ Hz (bias). Zero padding later makes the grid finer but does not improve physical resolution.</p>'),
      dims: t('每通道 10 段|512 点 Hann|重叠 50%', '10 segments per channel|512-point Hann|50% overlap'),
      note: t('论文设计准则 1：按目标频率间隔和所需平均次数选段长；补零只细化网格，不提高物理分辨率。', 'Thesis design rule 1: choose the segment length from the target frequency separation and the number of averages needed; zero padding refines the grid, not the physical resolution.'),
      build: (V, D) => V.segments(D.Y[0]) },
    { name: t('FFT 与自谱', 'FFT and autospectra'), flow: 'Ĝcc: 5 × 1025',
      tex: '\\hat G_{cc}(f_k)=\\frac{1}{K F_s U}\\sum_{s=1}^{K}\\big|X_{c,s}(f_k)\\big|^2,\\quad X_{c,s}=\\mathrm{FFT}_{2048}(x_{c,s})',
      html: t('<p>每段补零到 2048 点做 FFT，得到 0.0244 Hz 的频率网格，共 1025 条谱线。10 段的模平方取平均就是 Welch 自谱，$U=\\sum w^2$ 用来补偿窗的能量。五道谱墙对应五个测点，纵轴为 dB，同一阶模态的峰在各测点高低不同。</p>',
        '<p>Each segment is zero-padded to 2,048 points and transformed, giving a 0.0244 Hz grid of 1,025 spectral lines. Averaging the squared magnitudes over the 10 segments gives the Welch autospectrum; $U=\\sum w^2$ compensates for the window energy. The five walls are the five sensors on a dB axis: the same mode peaks at different heights at different sensors.</p>'),
      dims: t('5 × 1025 谱线|网格 0.0244 Hz|K = 10', '5 × 1,025 lines|0.0244 Hz grid|K = 10'),
      note: t('频域数组放在 PSRAM：PP 采样峰值 61,460 B，其中 PSRAM 20,484 B。', 'Spectral arrays live in PSRAM: PP peaks at 61,460 B, of which 20,484 B in PSRAM.'),
      build: (V, D) => V.spectra(D.auto.map((y, c) => ({ y, label: `G${c + 1}${c + 1}` }))) },
    { name: t('通道平均', 'Channel average'), flow: 'Ḡ: 1025',
      tex: '\\bar G(f_k)=\\frac{1}{5}\\sum_{c=1}^{5}\\hat G_{cc}(f_k)',
      html: t('<p>五条自谱逐线相加取平均。若某测点正好落在某阶振型的节点附近，它的谱里这一阶的峰会很弱，平均后各阶都能显出来。</p><p>平均后通道信息就没有了，这也是 PP 给不出振型的原因。后方淡色为五条原始自谱，前方白色为平均谱。</p>',
        '<p>The five autospectra are averaged line by line. A sensor that sits near a node of some mode barely sees that mode; after averaging, every mode shows up.</p><p>Averaging also throws away the channel information, which is why PP cannot give mode shapes. Faint at the back: the five autospectra; white in front: their average.</p>'),
      dims: t('5 条 → 1 条|1025 谱线', '5 curves → 1|1,025 lines'),
      build: (V, D) => V.spectra(D.auto.map((y, c) => ({ y, z: -3.2 + c * .6, op: .05 })).concat([{ y: D.avg, z: 2, color: 0xffffff, op: .35, label: 'Ḡ(f)' }])) },
    { name: t('突出度峰值检测', 'Prominence peak picking'), flow: t('4 个 f̂', '4 × f̂'),
      tex: '\\mathrm{prom}(k)=\\bar G_{\\mathrm{dB}}(f_k)-\\max\\big(m_{\\mathrm{L}}(k),\\,m_{\\mathrm{R}}(k)\\big)',
      html: t('<p>在 1–24 Hz 内找出所有局部极大值。对每个峰向左右走到更高的峰为止，取两侧的最低点 $m_\\mathrm{L}, m_\\mathrm{R}$，峰高减去两者中较高者即为突出度。按突出度取前四个，粉色光幕标出返回的频率。</p><p>相对周围谱的突出度比绝对幅值阈值稳健，但门限仍要按激励和噪声检查。PP、FDD 和 EFDD 共用同一套谱预处理，三者结果一致不能当作独立的证据。</p>',
        '<p>Find every local maximum between 1 and 24 Hz. From each peak walk left and right until a higher peak, take the lowest points on each side $m_\\mathrm{L}, m_\\mathrm{R}$; the peak height minus the higher of the two is its prominence. The four most prominent peaks are returned and marked by the pink sheets.</p><p>Prominence relative to the surrounding spectrum is more robust than an absolute amplitude threshold, but the setting still has to be checked against the excitation and noise. PP, FDD and EFDD share the same spectral preprocessing, so agreement among them is not independent evidence.</p>'),
      dims: t('局部极大值 → 按 prom 排序|返回 4 个候选', 'Local maxima → sort by prominence|4 candidates'),
      note: t('论文设计准则 2：用相对周围谱的突出度，而不是不加限定的绝对幅值阈值。', 'Thesis design rule 2: use prominence relative to the surrounding spectrum rather than an unqualified absolute threshold.'),
      build: (V, D) => V.spectra([{ y: D.avg, color: 0xffffff, op: .35 }], { D: 0, bz: 2.4, beams: D.pk.map(p => ({ f: p.f, label: p.f.toFixed(3) + ' Hz' })) }) }
  ],
  results: D => D.pk.map(p => ({ f: p.f }))
};
}
