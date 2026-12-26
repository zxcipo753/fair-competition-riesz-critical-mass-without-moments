# Critical mass dichotomies, perturbations, and coexistence counterexamples for fair-competition Riesz systems without spatial moments

**Peiwei Wu and Qian Peng** · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Arithmetic checks](verify.py) · [Citation](CITATION.cff)

Can changing just one part of the initial data turn a stationary system into one that collapses in finite time? In Theorem 12 two separated critical sources feed a one-way three-cycle. The three receivers can share a stationary density split between the sources. Concentrate the same receiver masses in one small ball instead and a synchronized solution collapses. The source profiles, their positions, every coefficient and all five masses stay fixed.

## Results and limits

The kernel is $K(x)=|x|^{-a}$ on $\mathbb R^d$ with $d\ge 2$, $0<a<d$ and diffusion exponent $m=1+a/d$. The solution class in Section 1 takes nonnegative integrable initial densities, with no spatial moment assumption. Collapse means finite maximal lifespan in this class, with the peak lower bound in (2).

| Where to read | Result |
| --- | --- |
| [Theorems 1–2](main.pdf#page=3) | Under detailed balance, every maximal solution is global for $S\le 1$. The peak decays for $S<1$ and stays bounded after restart at equality. For $S>1$ every maximal solution collapses, even when the initial energy is positive or undefined. |
| [Theorems 3–4](main.pdf#page=4) | Every interacting strongly connected component has a unique stationary multiplier. For $0<a\le d-2$ the largest reciprocal multiplier determines global existence for all data. Above threshold common-center radial solutions collapse. |
| [Theorem 5](main.pdf#page=33) and [Theorem 8](main.pdf#page=44) | A critical incoming arrow can produce infinite-time concentration. A supercritical internally balanced component permits a choice of data forcing every solution to collapse, even with other incoming arrows. |
| [Theorem 6](main.pdf#page=39) and [Theorem 7](main.pdf#page=42) | On each interacting directed mass ray there are expanding profiles below threshold and collapsing profiles just above it. Bounded ancient solutions characterize uniform decay on mass boxes. Corollary 7.1 gives stability across the Newtonian power at strictly subcritical parameters. |
| [Theorem 9](main.pdf#page=47) | For $d-2<a\le d-1$ the peak bound holds on the entire normalized box $0\le L_i\le M_c$. The estimates hold near each irreducible reversible stochastic matrix. With at least three species these neighborhoods contain genuinely nonreversible matrices. |
| [Theorem 10](main.pdf#page=51) | On an isolated strongly connected group with an internal edge, a supercritical global solution cannot retain its shape under common translation and dilation. The theorem also classifies the stationary and expanding cases. |
| [Theorem 11](main.pdf#page=54) | For independent internally balanced critical sources initialized at translates and dilates of Theorem 3 profiles, all data of a connected internally balanced receiver give global solutions exactly when its internal $S\le 1$. |
| [Theorem 12](main.pdf#page=58) | For any $N\ge 2$, any common input strength $\kappa>0$ and any $1<r<N$, sufficiently separated critical scalar sources allow both lifespans at receiver mass $rM_c$ per row. An irreducible stochastic receiver with unit speeds and identical inputs admits a synchronized collapsing trajectory. |
| [Theorem 13](main.pdf#page=61) | For $d-1<a<d$, weights violating detailed balance allow initial capped moment derivatives unbounded in both directions, even with uniform height and support bounds. |

Here $M_c$ is the unit scalar critical mass. In Theorem 9 the deficit $\Delta=\sum_i(M_c-L_i)>0$ gives $B_v(t)\le C(\Delta t)^{-d/(a+2)}$. For common speeds, synchronized examples show that this dependence on $\Delta$ is sharp and that the exact all-data threshold on the ray $L_i=rM_c$ is $r=1$.

The coexistence graph is reducible, and the two experiments have different receiver data. The example leaves open both the general all-data criterion for directed graphs when $d-2<a<d$ and the possibility of a supercritical global solution with changing shape on an isolated nonreversible component.

## Newtonian companion

Peiwei Wu and Qian Peng, [*A sharp mass dichotomy for multispecies Keller–Segel systems*](https://doi.org/10.5281/zenodo.25652309), Zenodo, December 26, 2026. The companion proves a unified elliptic and parabolic–parabolic sharp mass dichotomy for multispecies Keller–Segel systems. Its Theorem C and Section 10, *Separated equilibria and rigidity*, already give the Newtonian rigidity result, a construction with critical sources and a five-population example. The collapsing data there are radial about a common center.

The present paper treats the non-Newtonian range $d-2<a<d$, including singular forces. In Theorem 12 the sources keep their separated positions in both experiments. For any $\kappa>0$ and $1<r<N$ only the receiver data change. The required separation may depend on $\kappa$ and $r$.

## Reproduction

Run the following commands from the directory containing this file. Check the supplied files before rebuilding the PDF. The final command writes a separate copy.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
mkdir -p build
tectonic --keep-logs --outdir build main.tex
~~~

The verifier uses only the Python standard library and requires Python 3.8 or later with assertions enabled. It checks finite examples by exact arithmetic. It needs no data files or network connection. Tectonic may fetch TeX packages on first use. PDF metadata can differ between builds.

| Part of the paper | Selected checks |
| --- | --- |
| Sections 2, 5 and 15 | 72 polynomial integrations for (6a), 4,536 separated-kernel derivative identities and 12 choices of the tail parameter before the radius |
| Sections 6–7 | 45 paired interval computations, 20 spherical coefficients for each of 84 parameter pairs and 1,024 three-dimensional two-ball tangent comparisons |
| Sections 16 and 18 | 486 Gram comparisons, 486 centered skew identities, 125 two-center decompositions and 125 moving-center cancellations |
| Sections 19–20 | 136 mass splits among subcritical wells, 84 checks of the exponent iteration and 60 discrete phase averages |

These finite tests do not establish the continuum inequalities, compactness, PDE existence, uniqueness or collapse. The analytic proofs are in the paper, including the scalar weak free-energy class in Appendix A and the uniqueness argument in Appendix B.

The package is distributed under the [MIT License](LICENSE).
