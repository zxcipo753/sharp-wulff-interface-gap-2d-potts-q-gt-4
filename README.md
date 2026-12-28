# Exact Two-Sided Spectral Gap Rate Identity for Critical Planar Potts Dynamics (q > 4)

Peiwei Wu and Qian Peng · Version 1.0.0 · December 28, 2026  
Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification code](verify.py)

## Results

At the critical edge odds $v=\sqrt q$, let $m$ be the axial inverse connectivity length of the infinite free random-cluster measure. Theorem 1 identifies the common limit of $L^{-1}\log(1/\mathrm{gap})$ and $L^{-1}\log t_{\mathrm{mix}}(\epsilon)$ for fixed $0<\epsilon<1/2$. Time counts discrete updates and mixing uses worst-case total variation distance.

| Geometry | Common limit |
| --- | --- |
| Square torus of period $L$ | $m=2\beta_c\sigma_{\mathrm{od}}$ |
| Square with free boundary | $0$ |
| Square with wired boundary, or fixed perimeter color for spins | $0$ |

Single-edge heat bath applies to real $q>4$. For integer $q>4$ the result also covers single-spin heat bath and Swendsen–Wang dynamics. The zero rate leaves open the growth of the mixing time below the exponential scale.

Sections 3–9 prove the rate identity without assuming strict positivity of $m$. The full-range positivity input is [Duminil-Copin et al., Theorem 1.2(3)](https://arxiv.org/abs/1611.09877v2). Section 12 gives an independent elementary argument for $q\ge 2^{192}$.

Theorem 2 concerns a prescribed convex droplet detected by nested circuits. The probability cost and the logarithmic rate of the mean first-visit time are both half the perimeter in the free connection norm. Equation (21) takes the large-box limit first, using both lower and upper limits, and then shrinks the relative tube width. Section 11.4 specifies the initial laws and the bond observations for the spin chains.

## Run the finite checks

From the directory containing this README, run

```sh
python3 -IB verify.py
```

Python 3.9 or later suffices. The script uses only the standard library. It reads no input files and can run in isolation. A successful run prints a final `PASS` line and exits with status 0. Keep assertions enabled.

| Paper sections | What the program checks |
| --- | --- |
| 2–3 | Complementary dual components and winding ranks on small tori |
| 4–6 | Overlap losses, positive transfer forms, fixed partitions, cylinder sums and conditional strip comparisons |
| 8 | Color-indicator comparisons, complementary site crossings and terminal avoidance |
| 10 | The phase-partition bound on reversible four-state chains |
| 11–12 | Nested circuits, killed-chain survival and mean identities, and the face-deficit inequality |

The code uses integers and rational numbers. In Section 6.3 the separate-hub sum with all factors retained is $\widehat Z_{\mathrm{sep}}$. The helper `Z(d, h, "sep", v)` returns that sum divided by $q$. Divide the helper's value by $q$ once more to suppress one factor per hub. The killed refresh chain has zero residual spectral weight. A separate three-state path checks the contribution of a positive residual weight to the mean.

These finite calculations test individual steps. The infinite-volume limits and the asymptotic estimates are proved in the paper.

## Build and check the release

The source contains its bibliography and needs no external figures or data. With Tectonic and its LaTeX bundle available, build into a temporary directory to preserve the distributed files.

```sh
out="$(mktemp -d)"
SOURCE_DATE_EPOCH=1798459200 tectonic --reruns 2 --keep-logs --outdir "$out" main.tex
```

The build produces `main.pdf` and `main.log` in that directory. The distributed PDF was compiled with Tectonic 0.17.0. Different TeX installations can produce different PDF bytes.

To verify the distributed files on macOS, run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU coreutils, use `sha256sum -c SHA256SUMS.txt`. The [checksum manifest](SHA256SUMS.txt) covers the paper, source, verifier, README and [citation record](CITATION.cff). It excludes itself and the [Zenodo metadata](.zenodo.json). The citation record includes the preferred citation for the preprint.

## Author contributions and AI disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
