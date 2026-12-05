# 模态识别三维解剖

把六种仅输出模态识别方法逐步拆开。每个页面都在浏览器中对同一条合成记录实时运行算法，展示数据如何从原始加速度一路流到模态参数：构造了哪些矩阵，分解了什么，频率、阻尼和振型分别从哪里来。

合成记录是一座均匀五层剪切框架，每层一个加速度计，白噪声激励，50 Hz 采样 60 s。真实模态已知，所以每页最后都有一张识别结果与真值的对比表。

---

## 使用方法

- 拖动旋转，滚轮缩放，鼠标悬停在柱体或单元上读数。
- 点击右侧步骤，或按左右方向键逐步查看；自动播放会依次走完全部步骤。
- “隔离当前步骤”会淡化其他平台，突出当前一步；“总览”回到整条流水线。
- 每一步都列出公式、流出的数组尺寸和简短说明。
- 顶栏的语言切换可以打开同一页面的英文版。

---

## 六种方法

| 方法 | 域 | 页面内容 | 打开 |
|---|---|---|---|
| PP | 频域 | Welch 分段、自谱、通道平均、突出度取峰 | [中文](/LEARNING/SHM/OMA3D/pp-zh.html){target=_blank} / [English](/LEARNING/SHM/OMA3D/pp-en.html){target=_blank} |
| FDD | 频域 | 互谱矩阵立方体、逐谱线幂迭代、CMIF、振型 | [中文](/LEARNING/SHM/OMA3D/fdd-zh.html){target=_blank} / [English](/LEARNING/SHM/OMA3D/fdd-en.html){target=_blank} |
| EFDD | 频域 | MAC 限定的单自由度钟形带、逆 FFT、对数衰减求阻尼 | [中文](/LEARNING/SHM/OMA3D/efdd-zh.html){target=_blank} / [English](/LEARNING/SHM/OMA3D/efdd-en.html){target=_blank} |
| ITD | 时域 | 成对 NExT 互相关、错位矩阵、4 × 4 最小二乘、极点聚类 | [中文](/LEARNING/SHM/OMA3D/itd-zh.html){target=_blank} / [English](/LEARNING/SHM/OMA3D/itd-en.html){target=_blank} |
| ERA | 时域 | 相关块、Hankel 矩阵、SVD 定阶、平衡实现、z 平面极点、成对变体 | [中文](/LEARNING/SHM/OMA3D/era-zh.html){target=_blank} / [English](/LEARNING/SHM/OMA3D/era-en.html){target=_blank} |
| SSI-Cov | 时域 | 输出协方差、块 Toeplitz、可观矩阵与移位不变性、极点、成对变体 | [中文](/LEARNING/SHM/OMA3D/ssi-zh.html){target=_blank} / [English](/LEARNING/SHM/OMA3D/ssi-en.html){target=_blank} |

[PP](../PP/pp.zh.md)、[FDD 与 EFDD](../FDD/fdd.zh.md)、[ERA](../ERA/era.zh.md) 和 [SSI](../SSI/ssi.zh.md) 的文字页面有更详细的理论推导，并嵌入了对应的三维视图。

---

## 在线查看

下方查看器默认打开 ERA，可用顶部的方法按钮切换。

<iframe src="/LEARNING/SHM/OMA3D/era-zh.html" width="100%" height="860" loading="lazy" style="border:0;border-radius:8px" title="ERA 三维解剖"></iframe>

---

## 说明

- 参数是为演示选取的典型值（Welch 512 点 Hann 窗、50% 重叠、2048 点 FFT；ERA 取 15 × 10 个块行和块列；SSI 取 10 个块行）。换一条记录需要重新检查。
- 线性代数部分是精简的浏览器实现（单边 Jacobi SVD，特征值由特征多项式求根），只适合教学规模的小矩阵，不能当作参考库。
- EFDD 的阻尼受窗函数和钟形截断影响有明显偏差，页面如实展示，没有掩盖。
