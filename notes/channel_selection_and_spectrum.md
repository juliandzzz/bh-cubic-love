# Axisymmetric quadrupole spectra and selection rules for the balanced Schwarzschild quartic

At **fixed rank** $\ell$, a nonzero axisymmetric quadrupole makes both the mixed and the electric quartic strictly positive on every nonaxisymmetric mode, except that the pure electric quadrupole interaction is identically zero. This statement does not extend by rotation to a triaxial quadrupole: the known indefinite pure $2244$ invariant is consistent with the theorem. A second result concerns *coefficients* rather than quadratic forms. In the balanced ordered channels, the low-spin cancellations persist beyond the quadrupole pair, and every stretched sector vanishes at arbitrary ranks.

## 1. Modal action and its sign

Rotate the unique background axis to $z$. With $E_2=q\,\mathrm{diag}(1,1,-2)$, its tidal profile is $\tfrac12 E_{ij}n^in^j=-qP_2(\cos\theta)$. Expand the second profile $t_\ell=T_Ln^L/\ell!$ in harmonics orthonormal in $d\Omega/(4\pi)$, i.e. $t_\ell=\sum_m t_{\ell m}\sqrt{4\pi}Y_{\ell m}$ for the usual complex harmonics with $\int |Y_{\ell m}|^2 d\Omega=1$. Thus $\sum_m|t_{\ell m}|^2=\langle |t_\ell|^2\rangle$; in real STF normalization the latter is $\|T_L\|^2/[\ell!(2\ell+1)!!]$. For real tides the two real components at each $|m|>0$ have equal eigenvalue. Write the action as

$$ L_S=q^2 M^{2\ell+5}\sum_{m=-\ell}^{\ell} w^S_{\ell m}|t_{\ell m}|^2,\qquad S=EB,EE. $$

Here $S=EB$ denotes $E_2^2B_\ell^2$, or equivalently $B_2^2E_\ell^2$ with the *quadrupole* axisymmetric, by chirality complement. The eigenvalue $\lambda^S=q^2M^{2\ell+5}w^S$ is an action coefficient; the second derivative in the corresponding real coordinate is $2\lambda^S$. Only the indicated fixed-rank actions are being diagonalized, not a simultaneous Hessian with arbitrary ranks turned on.

Let $L=\ell(\ell+1)$, $z=m^2$, and define the positive monic radial norm

$$N_\ell=\int_{-1}^1T_\ell(x)^2dx=\frac{2^{2\ell+1}(\ell!)^2(\ell-2)!(\ell+2)!}{(2\ell+1)[(2\ell)!]^2},\qquad T_\ell\propto(x^2-1)P_\ell''.$$

**Spectrum.** For $\ell\ge3$,

$$ \boxed{\displaystyle w^S_{\ell m}=\frac{N_\ell z[P_S(L)-zR_S(L)]}{2L(L-2)(4L-15)(4L-3)^2}.} $$

| $S$ | $P_S(L)$ | $R_S(L)$ |
|---|---|---|
| $EE$ | $75L^5-499L^4+5204L^3-4008L^2+17352L-4320$ | $5L^4-4L^3+6936L^2-5976L+34560$ |
| $EB$ | $75L^5-499L^4-2356L^3+13632L^2+12312L-4320$ | $5L^4-4L^3-5664L^2+19224L+34560$ |

At $\ell=2$ use the exceptional brackets, not the continuation: $w^{EE}_{2m}=0$ and $w^{EB}_{2m}=64z(4z-1)/945$. For example, with $B_{xz}=B_{zx}=b$ the mean squared profile is $b^2/15$ and $z=1$. The action is $64q^2 M^9 b^2/4725$, as in the [Cartesian binary calculation](binary_12pn_dynamics.md).

**Derivation.** Self-adjointness of the angular projectors and $P_2^2=1/5+(2/7)P_2+(18/35)P_4$ turn the three polar $Q_J$ into diagonal matrix elements of the multipliers $1,P_2,P_4$. There are no axial contributions. With $\alpha_n^2=(n^2-z)/(4n^2-1)$, multiplication by $\cos\theta$ raises the rank with coefficient $\alpha_{\ell+1}$ and lowers it with $\alpha_\ell$. Thus its second and fourth moments are $u=\alpha_\ell^2+\alpha_{\ell+1}^2$ and $u^2+\alpha_\ell^2\alpha_{\ell-1}^2+\alpha_{\ell+1}^2\alpha_{\ell+2}^2$ (a blocked path has zero amplitude). It follows that

$$ \langle P_2\rangle_{\ell m}=\frac{L-3z}{4L-3},\qquad \langle P_4\rangle_{\ell m}=\frac{3[35z^2-5(6L-5)z+3L(L-2)]}{4(4L-15)(4L-3)}. $$

Insert these into $[A_0/5+(2/7)A_2\langle P_2\rangle+(18/35)A_4\langle P_4\rangle]/8$ using the [all-rank brackets](multipole_families.md). The divisor is $2\cdot2!\cdot2!$; it also applies to the mixed quadrupoles. In the fully repeated electric quadrupole action the divisor before polarization is $2\cdot4!$, but the entire action vanishes. This derivation gives the rational expressions above without fitting any mode.

**Sign proof.** For $L\ge12$ the denominator is positive and $0\le z<L$. Since $P-zR$ is affine in $z$, it suffices to check $P$ and $P-LR$; no sign assumption on $R$ is required. Here are their coefficients in *descending* powers of $u=L-12$:

| | $P(12+u)$ | $(P-LR)(12+u)$ |
|---|---|---|
| $EE$ | 75, 4001, 89252, 1048200, 6496200, 16934400 | 70, 3705, 75308, 721536, 3117960, 4233600 |
| $EB$ | 75, 4001, 81692, 793680, 3648600, 6350400 | 70, 3705, 80348, 895416, 5108760, 11793600 |

Both endpoints are strictly positive. Consequently $m=0$ is the **only** null mode for both sectors at $\ell\ge3$, including pure $2233$; at $\ell=2$ it is the only mixed null mode while **all five** electric modes vanish. There are no negative modes in the fixed-rank axisymmetric slice. For instance $P_{EE}-zR_{EE}=1058400(16-z)$ at $\ell=3$: the apparent second root lies outside the spin multiplet.

Uniformly in $|m|\le\ell$, $w^S_{\ell m}/N_\ell=(z/128)[75-5z/L+O(L^{-1})]$; the remainder is uniform because $z/L$ is bounded. Stirling's formula gives $N_\ell=\pi4^{-\ell}[1+O(\ell^{-1})]$. Hence for fixed $m\ne0$ the action weight is asymptotic to $75\pi m^2 4^{-\ell}/128$. These are mass-stripped, profile-normalized asymptotics, not a statement that the dimensionful EFT couplings approach a rank-independent value.

## 2. Which balanced channels vanish?

Write $K_J(ab\mid cd)$ for the mass-stripped Wilson coefficient of $Q_J(W_aW_b\mid\bar W_c\bar W_d)$, with the factorials of equal slots within each charge pair included. Absence of an invariant and a zero coefficient of an admissible invariant are different. The angular range is $\max(|a-b|,|c-d|)\le J\le\min(a+b,c+d)$. An odd total rank gives zero by parity; if either same-charge pair consists of equal ranks, its odd-$J$ projections vanish by exchange symmetry.

**Exhaustive finite survey.** For $(a,b)=22,23,24,33,34,44$, $c=\ell=2,\ldots,8$, $d=\ell+\delta$, $0\le\delta\le4$, the exact Toda kernel gives 210 ordered sectors: 98 excluded by parity and 532 channel entries in the remaining 112. Of these 532 entries, 171 are zero. The following table lists **every** zero in addition to parity and the equal-leg odd-$J$ rule, and no others in the stated grid.

| Fixed pair | High pair | Additional zero in the scan |
|---|---|---|
| $22,33,44$ | $\ell,\ell$ | $J=0$ iff $\ell\ne a$ |
| $23,34$ | $\ell,\ell+1$ | $J=1$ iff $\ell\ne a$ |
| $22$ | $\ell,\ell+4$ | entire sector (only $J=4$) |

For each fixed pair shown, the *listed zeros* hold for all $\ell\ge2$ under the indicated conditions. No interpolation or unbounded claim of nonvanishing for other spin entries is needed for the scan. The diagonal singlets at $a=2,3,4$ are $-32/15,-64/525,-1024/108045$; the diagonal dipoles at $a=2,3$ are $-256/135,-32/245$. For $24\mid\ell,\ell+2$ a singlet is not admissible. Its lowest spin, $2$, need not vanish even off diagonal: $K_2(24\mid35)=1024/135135$. Thus there is no general rule that the minimum spin vanishes.

The stronger unrestricted conjecture that these two off-diagonal zeros hold for **every** $a\ne\ell$ is consistent with the additional exact pairs $(a,\ell)=(5,2),(5,3),(5,4),(5,6),(5,7),(6,2),(6,5),(7,8)$, but is not proved here. At $a=\ell=5$ the singlet and dipole are $-512/654885$ and $-8192/9261945$. The singular factor $L_J(L_J-2)$ removes a shift degree of freedom at $J=0,1$; it does not set the *crossed* amplitudes to zero, nor even the direct dipole bracket.

The diagonal data themselves have a simple pattern: $K_0(aa\mid aa)=-N_a^2 a(a+1)(2a+1)/16$, and $K_1(a,a+1\mid a,a+1)=-N_aN_{a+1} a(a+2)(2a+1)(2a+3)/[8(a+1)]$, **verified for $2\le a\le8$ only**. Together with the off-diagonal zeros these suggest a diagonal kernel in rank space; they are not used in either all-rank proof.

### The adjacent quadrupole–octupole family

Put $s=\ell+1$ and $U=(4s^2-25)(4s^2-9)$. The entire ordered row for $\ell\ge3$, divided by $N_{\ell+1}$, is

| $J$ | $K_J(23\mid\ell,\ell+1)/N_{\ell+1}$ |
|---|---|
| 1 | $0$ |
| 2 | $70s/U$ |
| 3 | $3150(s^2-5)/U$ |
| 4 | $-14s(37s^2-400)/[15(s^2-4)U]$ |
| 5 | $-3528(s^2-5)/[5(s^2-4)(4s^2-9)]$ |

In contrast, at $\ell=2$ the unscaled row is $(-256/135,8/165,2408/495,2936/111375,-416/1125)$. For example, the unscaled row at $\ell=9$ is $(0,1048576/51187623233175,524288/59868565185,-131072/13960260881775,-458752/59868565185)$. The verifier compares, rather than fits, all entries at all intervening integer ranks.

### Finite-band identity over $\mathbb Q(\ell)$

The calculation uses the [affine Toda Hessian](toda_mhv_kernel.md), Eqs. (5)–(7), in its **three native pairings**. Here are the details that turn the cancellation into a polynomial certificate. Set $D=x^2-1$, $L_n=n(n+1)$, $c_n=2^n n!(n-2)!/(2n)!$, and strip $c_\ell c_{\ell+\delta}$ so that each high tide is $DP_n''=L_nP_n-2xP_n'$. Its lapse, lapse derivative, shift and trace are $-(L_n-2)DP_n'$, $-(L_n-2)L_nP_n$, $-DP_n''$, and $-2P_n'-2xDP_n''$. Keep the low radial polynomials $s_a=k_a/2$ in monic normalization.

* Direct polar spin $J$: expand $-L_J s_a s_b$ in $P_i'$ and divide its components by $L_i-L_J$; multiplication by $D$ gives the quadratic area. The $J=0$ area is zero. For $23$, $J=1$, its ratio to $D$ is $-2x^3/9-2x/15$.
* Crossed spin $j=\ell+k$: expand $s_aP_n'=\sum_i h_iP_i'$. In the polar case the mixed lapse divided by $D$ is $L_n(L_n-2)\sum_i h_i P_i'/(L_i-L_j)$; in the axial case it is zero. The angular triangle bounds restrict $k$ to $[-a,a]\cap[\delta-b,\delta+b]$ for the first crossing; swap $a,b$ for the second. Use the algebraic vector constraint for each crossed shift. The shift singularities at integer low ranks are treated directly rather than continued through a pole.
* All integrals are sums of $D x^r$ times two $P_n$ or $P_n'$ profiles. Multiplication by $x$ is tridiagonal in both bases. For two derivatives use $\int DP_n'P_i'=-2L_n\delta_{ni}/(2n+1)$; for one derivative use $DP_n'=n(xP_n-P_{n-1})$. For no derivatives use ordinary Legendre orthogonality. Finally each angular crossing is the bounded Racah sum with the **ordered** polar/axial reduced factors. The extra phase in the second crossed basis is retained. Ratios of factorials with the same slope in $\ell$ reduce to finite products, leaving only rational arithmetic.

For a concrete certificate on the stable symbolic range the table below gives the net raw direct, first crossed and second crossed dipole brackets in the form $B(-2O,H+O,-H+O)$ after stripping $c_\ell c_{\ell+1}$; the sum is identically zero. These are recoupled brackets *before* Wilson normalization. Write $A_k=4s^2-k^2$.

| $ab$ | $B$ | $H$ | $O$ |
|---|---|---|---|
| $23$ | $8s^2(s^2-1)^2/(5A_5 A_3 A_1)$ | $11s^6-126s^4-543s^2+3700$ | $s(3s^4+19s^2-160)$ |
| $34$ | $4s^2(s^2-1)^2/(105A_7 A_5 A_3 A_1)$ | $201s^8-4900s^6-22951s^4+727130s^2-2310840$ | $s(47s^6+272s^4-12547s^2+46788)$ |

For $aa\mid\ell\ell$ the direct singlet is absent and the two crossed pairings are equal; within each crossing its polar and axial sums cancel. The executable certificate performs the reduction above for each of $a=2,3,4$ and both adjacent low pairs, using symbolic $\ell\ge16$ and testing smaller ranks individually. The cutoff is a sufficient bound for nonnegative profile indices, fixed Racah ranges and nonsingular vector inversion; it is not a fitted transition rank. In particular no argument based on the missing direct monopole alone could yield this result.

## 3. All-rank stretched vanishing

**Theorem.** For integers $a,b,c\ge2$ and $d=a+b+c$, the only possible direct channel is polar $J=a+b=d-c$, and $K_{a+b}(ab\mid cd)=0$. In fact every real species assignment vanishes there. For $d>a+b+c$ there is no rotational invariant at all. In particular $22\mid26$, $22\mid37$, $23\mid27$ and $23\mid38$ vanish at saturation. This does **not** make every $22\mid 2,2k$ zero: $k=1,2$ give nonzero balanced sectors, $k=3$ saturates, and $k>3$ fails the triangle bound.

The cancellation is simplest in the [real radial kernels](../src/general_multipole.py), which compute the same matched quartic. It need not hold diagram by diagram in the Toda representation: already for $22\mid26$ the three raw Toda brackets are $(262144,-131072,-131072)/297297$. The proof below shows exactly why the radial orthogonality suggested by this example applies for arbitrary input ranks.

**Moment criterion.** If the polynomial $S$ is divisible by $D=x^2-1$ and has degree $\le d-2$, then $\int_{-1}^1 T_d S=0$. Indeed $S=D R$ with $\deg R\le d-4$ and $T_d\propto D P_d''$. Integrate by parts twice: $D^2 R$ and its first derivative vanish at both ends, and $(D^2R)''$ has degree $<d$. Equivalently $T_d/D$ is a Jacobi polynomial orthogonal to lower degrees with weight $D^2$. A useful endpoint identity is $D\mid[-(D A U')'+4AU/D]$ whenever $A$ is polynomial and $D\mid U$: at either end the two terms being subtracted equal $4A(U/D)$.

**Stretched quadratic field.** In any pairing, relabel the first two inputs $a,b$, put $j=a+b$, and let $[x^k]$ denote a leading coefficient at the indicated degree. All channels in all three pairings are polar. We use $H,\phi,K$ for the quadratic radial fields (the metric polynomial $K$ here is not a Wilson coefficient). The electric pair source has $H=hT_aT_b$ with

$$ h=\frac{4[(L_a-L_b)^2-L_j(L_a+L_b)]}{L_j(L_j-2)}=-\frac{8ab}{j(j-1)}. $$

For $V=\Sigma_{xA}$ and $C=\Sigma_{\mathrm{trace}}$ the coefficients $[x^{j-1}]V$ and $[x^j]C$ are $4ab(j+1)$ and $4ab$. This follows from $L_a+L_b-L_j=-2ab$ and $\deg k_n=n-1$. The source of $\phi$ is $H'/2-xH/D+2V/L_j-\Sigma_\phi$ (with $\Sigma_\phi$ the densitized scalar source in the radial kernel). It has degree at most $j-1$ and a factor $D$: the free derivative terms $(k_a k_b)'$ cancel and every remaining term vanishes at the endpoints. Triangular Green inversion in the monic $T_n$ basis therefore gives $D\mid\phi$ and $\deg\phi\le j-1$; no eigenvalue $L_n-L_j$ in this inversion vanishes. The constraint $K'=(xH-4\phi-2DV/L_j)/D$ has $[x^{j-1}]K'=h-8ab/j=jh$, and the algebraic metric equation gives

$$ [x^j]K=\frac{(j+3)jh-(j+L_j/2+2)h-4ab}{L_j-2}=h=[x^j]H. $$

In particular $K$ and $H$ have parity $j$, and their leading terms agree. This last equality, not just naive degree counting, is what lowers the obstruction below the resonant tide.

**Pure electric.** Use the response representation with output $d$ in each exchange. In the notation of the real radial kernel, $H_{\rm out}\propto H k_c/2-4\phi T_c$ has degree $\le d-1$ and a factor $D^2$. Consequently $H_{\rm out}'/2-xH_{\rm out}/D$ has degree $\le d-2$ and a factor $D$. The divergence terms proportional to $k_c'H,\phi'T_c,T_c'\phi$ have the same bounds. The remaining densitized scalar source has parity $d$, degree $\le d$ and a factor $D$. Its coefficient at degree $d$, denoting $k=[x^j]K$, is

$$ jc(k-h/2)+(k-h)L_c+(L_j+L_c-L_d)h/4=c(d+1)(k-h)=0. $$

The contact source has degree $\le d-2$ and a factor $D$ term by term. Thus all pure electric response moments vanish by the criterion.

**Two magnetic slots.** Place the largest rank in a magnetic slot, so the input consists of $E_a,E_b,B_c$. For the direct $EE\mid BB$ exchange, move the derivative off $T_d$ by parts. With $A=K-H/2$ the source multiplying $T_d$ is

$$ S=-(DA T_c')'+4A T_c/D+[8\phi'+(L_c+L_d-L_j)H/4]T_c. $$

It is divisible by $D$ by the endpoint identity; its degree-$d$ coefficient is $-c(d+1)h/2+(L_c+L_d-L_j)h/4=0$. Parity gives $\deg S\le d-2$. In the mixed contact the degree-$d$ coefficient cancels by $ab+(L_a+L_b-L_j)/2=0$, with the same parity and divisibility. For either crossed exchange let $E_eB_f$ be the two low fields which source spin $j=e+f$, and let $E_gB_d$ test it. The source $s_{ef}=-(D k_e T_f')'+(4k_e/D+8T_e')T_f$ is $D$-divisible of degree $\le j-1$. Its Green inverse $v$ shares both bounds. Transpose the radial Green operator (self-adjoint on the $T_n$ with regular endpoints and no free tide) and integrate by parts again. The test source becomes $-(D k_g v')'+(4k_g/D+8T_g')v$: it has a factor $D$ and degree $\le(g-1)+(j-1)=d-2$. This disposes of both crossings.

The three low ranks can be relabeled arbitrarily. The exact [quartic chiral Ward identity](toda_self_dual_proof.md) identifies every two-magnetic placement with its complementary two-electric placement under a quarter turn, and the all-magnetic action with the all-electric one. Odd magnetic multiplicity is excluded by time reversal. Thus every labeled real coefficient vanishes, and hence so does its balanced chiral projection, independent of the identical-slot factorials. This is a theorem for arbitrary $a,b,c$, not merely a fit to fixed low pairs.

## Reproduction and scope

From the project directory run:

```sh
python -B verification/sec4_channel_rules_spectrum.py
```

The [verifier](../verification/sec4_channel_rules_spectrum.py) separates four checks: the symbolic modal formula and sign certificates; all $42$ Cartesian harmonic probes $0\le m\le\ell$, $2\le\ell\le8$ in each of the three real sectors; the exact Toda scan and maximal-rank controls; and the rational finite-band certificates with their small-rank cases. Cartesian probes are the top harmonic of $\operatorname{Re}(x+iy)^m z^{\ell-m}$. They use independent real Wilson coefficients, Cartesian trace subtraction, and exact sphere moments: they do not call the closed-form spectral weight to generate the comparison amplitude. The proofs concern the matched local Lagrangian in the stated conventions, not a circular energy at fixed frequency or a new regularization of the horizon problem.
