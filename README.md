# Critical mass and collapse in directed Riesz systems without spatial moment assumptions

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485) · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Partial Lean 4 companion](https://github.com/zxcipo753/fair-competition-riesz-critical-mass-without-moments/releases/download/v2.2.1/directed-riesz-lean4-v2.2.1.tar.xz) · [Arithmetic checks](verify.py) · [Citation](CITATION.cff)

The [manuscript](https://doi.org/10.5281/zenodo.25673105) and its PDF are unchanged. The [formalization section](main.pdf#page=93) describes the archive available when the manuscript was written. This distribution adds a separate companion. Its scope includes the variational part of [Corollary 14.1](main.pdf#page=82) and a conditional reduction of its dynamics for a single normalized component.

Three populations attract one another around a one-way cycle. Can a change of spatial scale turn global diffusion into collapse while all masses and coefficients stay fixed? For a common power $1+q$ below the critical power $1+a/d$, the answer is yes. At equality, a mass-preserving dilation changes only the clock. The shape of the data and the directions of the interactions then matter.

## Reading the results

The kernel is $K(x)=|x|^{-a}$ on $\mathbb R^d$, with $d\ge2$ and $0<a<d$. The matrix of sensitivities is nonnegative. The spatial kernel is even. Globality for all data means that **every maximal solution from every datum** of the prescribed masses is global. A single collapsing solution refutes this property. The construction in Theorem 14 gives one choice of data from which every maximal solution collapses.

| Question | Result |
| --- | --- |
| [Which common powers admit a mass threshold?](main.pdf#page=85) | Theorem 16 gives a scaling obstruction for every $q>0$ with $q\ne a/d$. For $a/d<q<1$ all integrable data give global solutions. For $0<q<a/d$ sufficiently small height gives globality, and a fitted directed cycle has both behaviors on every point of a prescribed ray. |
| [When is the critical dichotomy complete?](main.pdf#page=3) | Theorems 1–4 give the local theory and the sharp detailed-balance dichotomy without moments. For $0<a\le d-2$ the stationary multipliers characterize globality for all data on arbitrary directed graphs. |
| [What is uniform near reversibility?](main.pdf#page=49) | Theorem 9 gives the closed mass box, the decay rate with a deficit, and a finite-time estimate for prescribed velocities. The matrix neighborhood is independent of the deficit and the bounds on the velocities. |
| [What forces collapse on a larger graph?](main.pdf#page=72) | Theorem 14 treats any interacting strongly connected component with every normalized mass strictly above $M_c$ in one normalization. Other components and arrows between components are allowed. The data can be radial. The continuation can break symmetry. |
| [What happens near the common profile?](main.pdf#page=83) | For $d-2<a<d$, Theorem 15 allows any irreducible stochastic matrix and speeds on an isolated component. Under the stated support, height, centering, second moment and energy restrictions, the peak has two-sided bounds for small common excess or deficit. At equality the solution converges exponentially in $L^1$ and $L^2$ to a translate and dilation of the optimizer. |

### The mass box and the common ray

At $q=a/d$, write $u_i=b_i v_i$ within an interacting component, with $D_i=c_i b_i^{-a/d}$ and $\chi_{ij}=c_iP_{ij}/b_j$ on its internal edges. Here $b_i,c_i>0$ and $P$ is row-stochastic. The normalized masses are $L_i=M_i/b_i$, and $M_c$ is the scalar critical mass with unit coefficients.

For an isolated group near an irreducible reversible matrix and any fixed positive speeds, the entire box $0\le L_i\le M_c$ has a uniform peak bound after restart. A positive deficit $\Delta=\sum_i(M_c-L_i)$ gives $B_v(t)\le C(\Delta t)^{-d/(a+2)}$. On the ray $L_i=rM_c$ in every row, the exact all-data threshold is $r=1$. [Section 16.10](main.pdf#page=59) follows a family from a reversible matrix to the one-way cycle at speeds $(1,2,5)$.

For $d-2<a<d$, fix a vector $h$ with $\sum_i\pi_i h_i>0$, where $\pi$ is the invariant probability of $P$. For sufficiently small $e>0$ depending on the direction, $L_i\ge(1+e h_i)M_c$ in every row suffices for collapse from suitable data along every maximal continuation. On the one-way three-cycle the law is uniform. Thus $h=(-1,1,1)$ works even though one row is below $M_c$. The general mixed-mass criterion and the possibility of global supercritical motion with changing shape in an isolated nonreversible group remain unresolved here.

### Guide to the proofs

- [Sections 11–15](main.pdf#page=34) cover critical concentration over infinite time, failure of radial field order above the Newtonian power, self-similar profiles on general rays, the ancient-solution criterion and forced collapse of balanced components.
- [Sections 16.3–16.9](main.pdf#page=50) combine a shell estimate, comparison up to the free boundary, a correction for rows of very different heights and an estimate in a moving frame. For $d-1<a<d$, [Theorem 13](main.pdf#page=70) explains why the uncorrected moment derivative can be arbitrarily negative.
- [Sections 17–19](main.pdf#page=60) classify fixed shapes, treat stationary critical sources and construct a reducible system with a stationary state and a collapsing trajectory at the same masses and source positions.
- [Sections 21.4–21.8](main.pdf#page=76) identify the limiting flux on the entire space. An annular example explains why the exterior transport must be accounted for before passing to the energy. The weighted inverse norm gives a bound independent of the observation time. Repeated recentering then retains the collapsing core and keeps the excess masses separate.

The Newtonian companion by Peiwei Wu and Qian Peng, [*A sharp mass dichotomy for multispecies Keller–Segel systems*](https://doi.org/10.5281/zenodo.25648489), includes the Newtonian rigidity and separated equilibria in Theorem C and Section 10. Section 1.1 of the present paper explains the relationship between the arguments.

## Lean 4 companion

**Partial formalization.** Lean proves the physical Riesz pairing identity, the directed energy bound on the closed mass box and rigidity at zero energy for an irreducible stochastic matrix with a supplied positive stationary probability. The common-ray result characterizes realizability and nonnegative energy for every shape. For the specified weak class, dilation transports maximal solutions in both directions. PDE existence, the estimates needed to restart the evolving core and the dynamical dichotomies remain analytic.

The companion contains 48 library modules and an umbrella, with 398 theorems among 654 explicit declarations. The archived Nanoda check covers 51,293 declarations including dependencies and generated names. The only axioms are `propext`, `Classical.choice` and `Quot.sound`. See `LEAN_BUNDLE/SCOPE.md` for the analytic hypotheses and `LEAN_BUNDLE/paper.json` for the manuscript and distribution hashes.

### Regular return in §§21.6–21.7

In `LEAN_BUNDLE/SCOPE.md`, read the return criterion under the stated absolute continuity, evolution and symmetric pairing hypotheses. Write $N=\mathcal N$ for the weighted inverse norm in §21.6. The precise criterion in `DualReturn.regular_return` is as follows.

> Let $0\le a<b\le S$. Assume the cost is nonnegative almost everywhere on $(0,S]$, $N(0)<(b-a)\eta$, each $F_k$ is interval integrable on $[a,b]$, and $\int_a^b F_k\to\int_a^b\mathrm{cost}$. If each good set has full measure in $(a,b]$, every sufficiently large $k$ admits a good $t\in(a,b]$ with $F_k(t)<\eta/2$.

Here `hi` gives interval integrability and `hconv` requires convergence to the integral of the cost on the same window. For $F_k=F_b/e_k$, the cost is $\mathfrak f(f(t))$. Section 21.5 supplies this limit analytically. The good sets may depend on $k$.

## Reproduction

Download the [companion archive](https://github.com/zxcipo753/fair-competition-riesz-critical-mass-without-moments/releases/download/v2.2.1/directed-riesz-lean4-v2.2.1.tar.xz) into the directory containing this file if it is absent. Run the commands there. The final command builds into a separate directory to preserve the supplied PDF. Tectonic needs a populated cache when used offline.

~~~sh
export OMP_NUM_THREADS=1
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
mkdir -p build
tectonic --only-cached --keep-logs --outdir build main.tex
~~~

The verifier uses the Python standard library with assertions enabled on Python 3.8 or later. It needs no external data. The following counts describe finite arithmetic checks.

| Argument | Selected checks |
| --- | --- |
| Local estimates and comparison | 72 polynomial integrations, 4,536 separated-kernel derivative identities, 45 paired interval computations, 20 spherical coefficients for each of 84 parameter pairs and 1,024 two-ball comparisons in dimension three |
| Critical and off-critical scaling | 250 mass scalings, 250 height normalizations and 84 synchronized cycle lifts |
| Pressure and boundary terms | Polynomial coefficient comparisons in both positive-pressure branches for 101 rational exponents, plus 126 endpoint and ratio tests at nine exponents |
| Centering and inverse norm | 3,159 centered skew and variance identities, 315 weighted spatial chains and 108 direct rational solves on spatial cycles, each with three negative controls |
| Iteration | Recentered moments, geometric time sums, the three signs of the mass perturbation and the decreasing energy allowances at equality |

The arithmetic checks concern finite examples. To check the archive separately, run the following commands from the package directory.

~~~sh
tar -xJf directed-riesz-lean4-v2.2.1.tar.xz
cd LEAN_BUNDLE
python3 -I -B check_hashes.py
python3 -I -B audit_export.py
~~~

These offline checks verify the digests, inventory and exported dependency records. They do not replay proofs. The remote proof-checking logs and configuration are included in the archive.

The package is distributed under the [MIT License](LICENSE).

## Author contributions and use of AI

Peiwei Wu and Qian Peng developed the mathematical framework and proof strategy, reviewed the manuscript and take responsibility for its content. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, Lean 4 formalization and manuscript preparation.
