# Schwarzschild cubic families with two quadrupoles

Let the ordered ranks be `(2,2,ℓ,ℓ+δ)`, let `A_J` denote the contact-plus-three-exchanges obstruction bracket in the `(12|34)` basis of [arXiv:2612.04246](https://arxiv.org/abs/2612.04246), and let `N_r = ∫₋₁¹ T_r² dx` for monic `T_r`. These are the brackets before multiplying by `1/(8π)` and dividing by the multiplicity factorials. In the project’s angular-average basis `Q_J = Π_J/(4π)`, the real-field Wilson coefficient is `A_J/[2∏_{species,rank}m!]` with `M^(2ℓ+δ+5)` stripped off. For `W = E+iB`, the coefficient of `Q_J(W₂ W₂ | W̄_ℓ W̄_{ℓ+δ})` is `[A_J(EEEE)−A_J(EE|BB)]/(8∏_{species,rank}m!)`: the divisor is 32 at `δ=0` and 16 at `δ=2`. This last conversion uses identities verified within these two families, not an all-multipole or all-orders Ward assumption.

## Closed forms

- `δ=0`, `ℓ≥3`: set `L=ℓ(ℓ+1)` and `D=(4L−15)(4L−3)`. Divide the brackets by `N_ℓ`. For `EEEE` and `BBBB` the result is
  - `J=0`: `8(15L³−62L²+24L+360)/D`.
  - `J=2`: `−2(165L⁴−818L³−3372L²+7416L−23760)/(L D)`.
  - `J=4`: `−8(5L⁴−4L³+6936L²−5976L+34560)/[27 L(L−2)(4L−3)]`.
  - `EE|BB` has the same `J=0`; its `J=2` replaces `−3372L²+7416L` by `4188L²−7704L`, and `J=4` replaces `6936L²−5976L` by `−5664L²+19224L`.
  - At `ℓ=2` the pure brackets are zero; the mixed brackets for `J=0,2,4` are `1024/15, −3328/15, 4096/135` instead. Do not extrapolate the diagonal formula to this case.
- `δ=2`, `ℓ≥2`: set `y=ℓ(ℓ+3)`. In both sectors `A₂/A₄=−3y/[(2ℓ−1)(2ℓ+7)]` when `A₄≠0` (equivalently, use this factor times `A₄` for all `ℓ`).
  - Pure `A₄/N_{ℓ+2}=4(ℓ−2)(ℓ+5)(5y²+64y+168)/[3ℓ(ℓ+1)(ℓ+2)(ℓ+3)]`, reproducing the paper and extending to its zero at `ℓ=2`.
  - Mixed `A₄/N_{ℓ+2}=4(5y²+14y+368)/[3(ℓ+1)(ℓ+2)]` for `EE|BB`.
- The axial direct brackets vanish: the direct exchange has an identical-rank-and-species pair, and the two crossed contributions cancel under the exchange of those legs. For the complex coupling the same cancellation holds for two identical `W₂` tides after summing species orderings.
- `δ=1`: no invariant in these stationary sectors. Spatial inversion contributes `(-1)^(Σℓ_i+N_B)`, with `B` of opposite intrinsic parity; here `Σℓ_i=2ℓ+5` is odd. Time reversal (reversal of the stationary twist) excludes odd `N_B`, so spatial parity excludes everything left. This is not a vanishing based only on equal quadrupoles or on axisymmetry.

### Mixed species orientations

`BB|EE` has the same bracket as `EE|BB` at the same ordered ranks. For `EB|EB`, the odd-spin direct exchange vanishes but the odd-spin crossed terms need not cancel: the two crossed pairings contribute their difference. Exchanging the two rank-2 legs multiplies the direct polar overlap by `+1` and the direct axial overlap by `−1`. Thus `BE|EB` has `(-1)^J` times the `EB|EB` bracket. The explicit reduction gives the same phase for `EB|BE`, and equality for `BE|BE`.

For `δ=0`, `ℓ≥3`, the `EB|EB` coefficients divided by `N_ℓ` are:

| `J` | `A_J/N_ℓ` |
|---|---|
| 0 | `0` |
| 1 | `−40(L−6)(3L²+7L+30)/(3 L D)` |
| 2 | `7560(L−2)/D` |
| 3 | `20(13L⁴−44L³+24L²−216L+2160)/[9 L(L−2) D]` |
| 4 | `−5600/[3(4L−3)]` |

At `ℓ=2, δ=0` the five raw brackets are `−512/15, −128/27, 1664/15, 128/27, −2048/135`.

For `δ=2`, `ℓ≥2`, the `EB|EB` coefficients divided by `N_{ℓ+2}` are:

| `J` | `A_J/N_{ℓ+2}` |
|---|---|
| 2 | `1680/(4y−7)` |
| 3 | `−4(2y³+7y²−4y−140)/[y(y+2)(4y−7)]` |
| 4 | `−560/y` |

In both families the complex `K_J` for even `J` is the corresponding `EB|EB` bracket divided by 16 for `δ=0` or 8 for `δ=2`; odd `K_J` vanish.

## Exact reduction

Use `h=x²−1`, `q_n=T_{n+2}/h`, and `p_n=T′_{n+2}`. Here `q_n` is the monic `C_n^(5/2)`. With `b_n=n(n+4)/[(2n+3)(2n+5)]`, the Gegenbauer recurrence gives `x q_n=q_{n+1}+b_n q_{n−1}`, `p_n=(n+2)q_{n+1}−(n+3)b_n q_{n−1}`, and `N_{n+2}/N_{n+1}=b_n` for `n≥1`. This gives the weighted `h²` Gram matrix and contracts every term after expanding at most eight powers of `x`. Each term has two high and two fixed low profiles (also in the spectral source projections); in the `(22|ℓ,ℓ+δ)` channel only `n=3` propagates. The crossed range is `n=ℓ±1` for `δ=0` and only `n=ℓ+1` for `δ=2`.

The single-`h` parts also contract at fixed cost. The Gegenbauer generating function implies `C_n^(5/2)=Σ_{r=n,n−2,…}(2r+3)C_r^(3/2)/3`. With `∫(1−x²)(C_r^(3/2))² dx=2(r+1)(r+2)/(2r+3)`, the overlapping sum reduces by two-step telescoping to

```text
∫ h C_a^(5/2) C_b^(5/2) dx = −(m+1)(m+2)(m+3)(m+4)/18
m = min(a,b), a ≡ b (mod 2); otherwise the integral is zero.
```

To see the telescoping directly, `(m+1)(m+2)(m+3)(m+4) − (m−1)m(m+1)(m+2) = 4(2m+3)(m+1)(m+2)`. The unnormalized-to-monic conversion between two degrees a fixed distance apart is a finite product of the leading-coefficient ratios `c_{n−1}/c_n = n/(2n+3)`.

The electric radial expressions are Eqs. (E7), (E10), (E11) and (E12)–(E13) of the paper, taken before recoupling. For the monopole, cancel the auxiliary angular eigenvalue denominators before substituting zero (as prescribed in the paper). The magnetic and mixed radial expressions are the projections of the stationary equations in `src/general_multipole.py`. In an electric–magnetic pair with one quadrupole, division by `h` converts the source to `(4L+16)xq + 4p` for the low electric rank, or to `(8+48/(L−2))xq + (8+24/(L−2))p` for the high electric rank. A polar high electric pair with two low magnetic legs requires only its `T₃` projection: writing `F=4h(x²+1)`, integrate `F h(K′)′` by parts in the algebraic formula for the quadratic angular metric `K`. The weight on `K′` is `4xF−(hF)′=−8xh²`; inserting `K′` and integrating the original `8h²φ′` term leaves the weight `32[1/(J(J+1)−2)−1]xh` on `φ`. At `J=0`, use the regular small-spin equations and the primitive `(−h²/x)′ = −(F/2+h²)/x²`, whose endpoint terms vanish also at the interior split `x=0` because `x²H=O(x²)` there.

The angular recoupling is a bounded Racah sum. All factorial arguments are affine in `ℓ`; group them by slope, cancel common factorials, and leave finite rising products. The reduced 3j factors and the 6j prefactor combine to the positive square root of the resulting rational square; the signed Racah-sum phases are kept separately. A swapped crossed pairing has the extra phase `(-1)^J`; thus the even direct channels get twice one crossed contribution whenever the two low fields are identical. For the opposite-species pairings the proof instead computes both representatives explicitly. If `P` is the pure bracket, `M` the `EE|BB` bracket, and `R,S` the two distinct alternating mixed brackets on even `J`, the exact reductions give `BBBB=P`, `BB|EE=M` and `R+S=P−M`. The two same-charge magnetic insertions have negative sign because `B(W)=−i/2` and `B(W̄)=+i/2`; the four split-charge insertions have positive sign. Thus the coefficient is `[2P−2M+2(R+S)]/[32∏m!]=(P−M)/[8∏m!]`.

The symbolic reduction is valid for `ℓ≥12` without extending the Gegenbauer rules to negative degrees: every high profile starts at degree at least `ℓ−3`, a derivative lowers it by at most one, and at most eight `x` steps follow. Spins in the Racah bounds and spectral denominators are then admissible. Below that bound the verifier evaluates each tuple using exact polynomial integration and integer Wigner symbols in the independent general-rank kernel, including the monopole/dipole branches and the fully repeated quadrupole. The checks are not interpolation and do not independently rederive the general-rank field equations from Einstein gravity. No claim beyond these two complex families or about all-order duality is needed.

Run from the project root: `python -B verification/sec5_infinite_families.py`.
