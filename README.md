# Exact Two-Sided Spectral Gap Rate Identity for Critical Planar Potts Dynamics (q > 4)

Peiwei Wu and Qian Peng · First release v1.0.0 on December 28, 2026
Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

**The [revised source](main.tex) contains the current results.** The [PDF](main.pdf) is the unchanged [first release](https://doi.org/10.5281/zenodo.25706221). It predates the extensions below. The revised source has not been typeset in this copy. The citation and repository metadata retain the original release date and identifier.

## Results in the revised source

At critical edge odds $v=\sqrt q$, let $m$ be the axial inverse connectivity length of the infinite free random-cluster measure. Theorem 1 identifies the common limit of $L^{-1}\log(1/\mathrm{gap})$ and $L^{-1}\log t_{\mathrm{mix}}(\epsilon)$, using discrete updates and worst-case total variation. For rectangles of bounded aspect ratio, $L$ is the shorter side.

| Geometry | Fixed tolerance | Common limit |
| --- | --- | --- |
| Rectangular torus | $0<\epsilon<q/(q+1)$ | $m=2\beta_c\sigma_{\mathrm{od}}$ |
| Free rectangle | $0<\epsilon<1$ | $0$ |
| Wired rectangle, one prescribed perimeter color for spins | $0<\epsilon<1$ | $0$ |

Single-edge heat bath and Chayes–Machta dynamics apply to real $q>4$. At integer $q>4$ the result includes single-spin heat bath and Swendsen–Wang. Section 9 gives the cylinder version and its boundary conditions. The zero rate allows subexponential growth.

Sections 3–9 derive the rate identity. Strict positivity for all $q>4$ uses [Duminil-Copin et al., Theorem 1.2(3)](https://arxiv.org/abs/1611.09877v2). Section 12 gives a separate elementary lower bound, positive in particular for $q\ge 13^4$. Appendix A gives an alternative transfer argument.

Section 10 proves an exponential law for exit from torus barrier events under the corresponding conditional equilibrium laws. For single-edge heat bath it also covers the respective empty and full starts. Exiting one event may precede reaching the other. For single-spin heat bath the first $q$ positive eigenvalues of $I-P$ are $e^{-mL+o(L)}$. Section 10.5 relates the next rate to the worst mean entrance time into the union of the barrier events.

Theorem 2 studies prescribed convex droplets detected by nested circuits. Both the probability cost and the mean first-visit exponent are half the perimeter in the free connection norm. The original iterated limits are retained. The revision also proves the single limit when $\delta_L\to0$ and $L\delta_L\to\infty$, and treats compact families of shapes. Section 11 specifies the initial laws, the optional bulk tests and the observations of the spin chains.

## Run the finite checks

From the directory containing this README, run

```sh
python3 -IB verify.py
```

Python 3.9 or later suffices. The script uses only the standard library. It reads no input files and can run in isolation. A successful run prints a final `PASS` line and exits with status 0. Keep assertions enabled.

| Paper sections | What the program checks |
| --- | --- |
| 2–3, 10 | Dual components, winding ranks, rank-sector masses and local odds at rank-zero states with rank-zero neighbors |
| 4–6 and Appendix A | Overlap losses, strip doubling, transfer forms, fixed partitions, wiring and conditional strip comparisons |
| 8–9 | Color indicators, complementary site crossings, terminal avoidance and the active-label form bounds on a triangle |
| 10–11 | Phase-partition inequalities, nested circuits, killed-chain survival and mean identities |
| 12 | The face deficit with alternating bonds and the two row matrices |

The code uses integers and rational numbers. In Section 6.3 the separate-hub sum with all factors retained is $\widehat Z_{\mathrm{sep}}$. The helper `Z(d, h, "sep", v)` returns that sum divided by $q$. Divide the helper's value by $q$ once more to suppress one factor per hub. The killed refresh chain has zero residual spectral weight. A separate three-state path checks the contribution of a positive residual weight to the mean.

These finite calculations test individual steps in the [source](main.tex). The infinite-volume limits and the asymptotic estimates are proved in the paper.

## Build the revised source and verify the files

The source contains its bibliography and needs no external figures or data. With Tectonic and its LaTeX bundle available, build into a temporary directory to preserve the distributed files.

```sh
out="$(mktemp -d)"
SOURCE_DATE_EPOCH=1798459200 tectonic --reruns 2 --keep-logs --outdir "$out" main.tex
```

The build produces `main.pdf` and `main.log` in that directory. The original PDF was compiled with Tectonic 0.17.0. A new build is needed for the revised source. Different TeX installations can produce different PDF bytes.

To verify the distributed files on macOS, run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU coreutils, use `sha256sum -c SHA256SUMS.txt`. The [checksum manifest](SHA256SUMS.txt) covers the original PDF, revised source, verifier, README, [citation record](CITATION.cff) and [Zenodo metadata](.zenodo.json). It excludes itself. The citation record includes the preferred citation for the preprint.

## Author contributions and AI disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
