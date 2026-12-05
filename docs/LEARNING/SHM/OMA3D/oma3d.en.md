# Operational Modal Analysis in 3D

Six output-only modal identification methods, opened up step by step. Every page runs its algorithm live in your browser on the same synthetic record and shows how the data move from raw accelerations to modal parameters: which matrices are built, what is decomposed, and where frequencies, damping and mode shapes come from.

The record is a uniform five-storey shear frame with one accelerometer per floor, driven by white noise and sampled at 50 Hz for 60 s. Because the true modes are known, each page ends with a table comparing the identified modes with the ground truth.

---

## How to use

- Drag to rotate, scroll to zoom, and hover over bars or cells to read their values.
- Click a step in the right panel, or press the left and right arrow keys, to walk through the pipeline. Autoplay steps through it for you.
- Isolate step fades the other plates so the current one stands out. Overview flies back to the whole pipeline.
- Each step lists its formula, the array sizes that flow out of it, and a short explanation.
- The language switch in the top bar opens the same page in Chinese.

---

## The six methods

| Method | Domain | What the page walks through | Open |
|---|---|---|---|
| PP | Frequency | Welch segments, autospectra, channel average, prominence peaks | [English](/LEARNING/SHM/OMA3D/pp-en.html){target=_blank} / [中文](/LEARNING/SHM/OMA3D/pp-zh.html){target=_blank} |
| FDD | Frequency | Cross-spectral matrix cube, power iteration per line, CMIF, mode shapes | [English](/LEARNING/SHM/OMA3D/fdd-en.html){target=_blank} / [中文](/LEARNING/SHM/OMA3D/fdd-zh.html){target=_blank} |
| EFDD | Frequency | MAC-limited SDOF bell, inverse FFT, logarithmic decrement for damping | [English](/LEARNING/SHM/OMA3D/efdd-en.html){target=_blank} / [中文](/LEARNING/SHM/OMA3D/efdd-zh.html){target=_blank} |
| ITD | Time | Pairwise NExT correlations, shifted matrices, 4 × 4 least squares, pole clustering | [English](/LEARNING/SHM/OMA3D/itd-en.html){target=_blank} / [中文](/LEARNING/SHM/OMA3D/itd-zh.html){target=_blank} |
| ERA | Time | Correlation blocks, Hankel matrices, SVD order selection, balanced realisation, z-plane poles, pairwise variant | [English](/LEARNING/SHM/OMA3D/era-en.html){target=_blank} / [中文](/LEARNING/SHM/OMA3D/era-zh.html){target=_blank} |
| SSI-Cov | Time | Output covariances, block Toeplitz, observability matrix and shift invariance, poles, pairwise variant | [English](/LEARNING/SHM/OMA3D/ssi-en.html){target=_blank} / [中文](/LEARNING/SHM/OMA3D/ssi-zh.html){target=_blank} |

The text pages for [PP](../PP/pp.en.md), [FDD and EFDD](../FDD/fdd.en.md), [ERA](../ERA/era.en.md) and [SSI](../SSI/ssi.en.md) cover the theory in more depth and embed the matching 3D view.

---

## Live viewer

The viewer below starts with ERA. Use the method buttons at its top to switch.

<iframe src="/LEARNING/SHM/OMA3D/era-en.html" width="100%" height="860" loading="lazy" style="border:0;border-radius:8px" title="ERA 3D anatomy"></iframe>

---

## Notes

- Parameters are typical values chosen for the demonstration (Welch 512-point Hann window with 50% overlap and a 2048-point FFT; ERA with 15 × 10 block rows and columns; SSI with 10 block rows). A different record needs them checked again.
- The linear algebra is a compact browser implementation (one-sided Jacobi SVD, eigenvalues from characteristic-polynomial roots). It is meant for small teaching-size matrices, not as a reference library.
- Damping from EFDD is visibly biased by the window and the band truncation. The pages show this rather than hide it.
