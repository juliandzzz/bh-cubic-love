# Self-Dual Toda Integrability, the Transverse MHV Hessian, and Nonlinear Electric–Magnetic Love Numbers of Schwarzschild Black Holes

Exact rational symbolic kernels, proofs, research notes, LaTeX manuscript (`paper/main.tex`, `paper/main.pdf`), and reproducible verification suite accompanying our study of stationary nonlinear electric and magnetic tidal Love numbers of 4D Schwarzschild black holes.

Built with [SymRS](https://github.com/juliandzzz/symrs) (exact polynomial, rational-function, and symbolic calculus backend in Rust/Python) alongside independent SymPy polynomial/Racah cross-checks.

## Key Results Verified in Exact Rational Arithmetic

1. **All-Orders Self-Dual Toda Vanishing & Exact Cubic $SO(2)$ Duality (§3):** Purely self-dual stationary perturbations reduce exactly to the 3D Boyer–Finley–Plebański dispersionless Toda equation $F_{xx} + \Delta \log F = 2$, preserving Petrov type D eigenvalues in $E - iB$. Finite-$A_{N-1}$ Veronese Gram tau-determinants and their $h = 2/N \to 0$ continuum limit prove $I_\ell^{\rm SD}(r) = 0$ to all orders, killing all $(d,0)$ and $(d-1,1)$ Love vertices and enforcing exact cubic $SO(2)$ duality ($\kappa^{(B^4)} = \kappa^{(E^4)}$).
2. **Transverse Toda MHV Hessian & All-Rank Structural Theorems (§4):** Perturbing an arbitrary Toda background by one opposite-chirality tide yields an off-shell quadratic Hessian strictly affine in $F$. Its three-diagram Green pairing generates all balanced couplings $K_J$, proves all-rank $J=0,1$ Kronecker-delta orthogonality ($K_0(aa|cc) \propto \delta_{ac}$, $K_1(a,a+1|c,c+1) \propto \delta_{ac}$), and unifies all-orders coaxial electromagnetic Ernst polynomiality with coaxial Toda vanishing and universal electromagnetic stretched vanishing.
3. **Complete Cubic Catalog Through 15PN & Closed-Form Infinite Families (§5):** Exact Cartesian STF bases and Wilson coefficients across pure electric, pure magnetic, and mixed sectors (including the new 12PN $E_2^2 B_2^2$ sector and all 14PN/15PN contacts), plus closed-form infinite families $(2,2;\ell,\ell)$, $(2,2;\ell,\ell+2)$, and $(2,3;\ell,\ell+1)$.
4. **Leading 12PN Binary Dynamics & Axisymmetric Spectral Positivity (§6):** Exact first-principles circular-orbit energy shift $\delta E_{12\rm PN}(x) = +\frac{1472}{1575} M\nu^4(1-5\nu+5\nu^2)x^{13}$, full 4D vacuum Einstein verification $R^{(4D)}_{\mu\nu}[g] \equiv 0$, and an all-$\ell$ spectral positivity theorem on all $m \neq 0$ modes of physical $E_2^2 B_\ell^2$ ($\ell \ge 2$) and $E_2^2 E_\ell^2$ ($\ell \ge 3$).
5. **Degree-Five ($d=5$) All-Multipole Zero Running & Matching Audit (§7):** Proof that every fourth-order decaying logarithm $[D_\ell \log x] = 0$ for arbitrary multipoles and arbitrary independent cubic Love coefficients (vanishing cubic-to-quartic RG mixing), exact $p=3$ Toda boundary feedback ($\mp 782336/5775$), 100% cubic exhaustion of audited $x^{-\ell-1}$ metric tails, and reciprocity counterexamples pinpointing regulated $D$-dimensional subtraction.

## Repository Layout

```text
bh-cubic-love/
├── paper/
│   ├── main.tex              # Complete research manuscript (LaTeX source)
│   └── main.pdf              # Compiled manuscript PDF
├── src/                      # Core symbolic kernels (library modules)
│   ├── ernst_perturb.py      # Fermi-Ernst CMode algebra, Legendre basis & projections
│   ├── solver.py             # Exact 3D perturbative Einstein-Ernst solver (through cubic)
│   ├── general_multipole.py  # Real radial kernels, Racah crossing & Wilson coefficients
│   ├── multipole_families.py # Closed-form infinite multipole families
│   ├── toda_mhv.py           # Affine Toda transverse Hessian & three-diagram MHV kernel
│   ├── cartesian_stf.py      # Cartesian STF contractions & harmonic decompositions
│   ├── metric_4d_12pn.py     # Horizon-regular 4D metric reconstruction for 12PN E2^2 B2^2
│   └── quartic_d5.py         # Exact fourth-order (d=5) radial differential-algebra solver
├── verification/             # Reproducible section-by-section verification scripts
│   ├── verify_all.py         # Master runner (--fast runs the 10-check core suite)
│   ├── sec3_self_dual_toda.py
│   ├── sec4_toda_mhv_hessian.py
│   ├── sec4_low_spin_orthogonality.py
│   ├── sec4_axisymmetric_ernst.py
│   ├── sec4_channel_rules_spectrum.py
│   ├── sec5_catalog_summary.py
│   ├── sec5_catalog_mixed.py
│   ├── sec5_catalog_general.py
│   ├── sec5_infinite_families.py
│   ├── sec5_odd_parity.py
│   ├── sec5_reference_ancillary.py
│   ├── sec6_12pn_binary_dynamics.py
│   ├── sec6_4d_einstein_exact.py
│   ├── sec7_d5_no_running_proof.py
│   └── sec7_quartic_d5_audit.py
└── notes/                    # Detailed derivation memos backing each section
```

## Running the Verification Suite

Install [SymRS](https://github.com/juliandzzz/symrs) and `sympy` in a Python 3.11+ environment, then run:

```bash
# Fast core verification suite (10 checks covering every section, ~1.5-2 min)
python -B verification/verify_all.py --fast

# Full verification suite (21 checks including all heavy 3D GR catalogs & d=5 proofs)
python -B verification/verify_all.py
```

To include the external Wolfram ancillary comparison against `arXiv:2612.04246` (`coefficients.wl`), pass `--ancillary /path/to/coefficients.wl` (or set `BH_CUBIC_LOVE_ANCILLARY`) when running `verification/sec5_reference_ancillary.py`.

## Building the Paper

```bash
cd paper && pdflatex main.tex && pdflatex main.tex
```

## License

MIT + NO CLAUDE License (`MITNC-1.0`). See [LICENSE](LICENSE).
