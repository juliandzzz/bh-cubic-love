# The transverse Hessian of the Schwarzschild Toda family

**Result.** In stationary complexified vacuum gravity, one opposite-chirality tide on an arbitrary self-dual background reduces to a scalar equation adjoint to the Toda Jacobi equation, a two-dimensional vector constraint, and a forced Toda Jacobi equation. The quadratic response is their Green pairing. In a conformal gauge on the angular spheres the off-shell Hessian is **linear in the exact Toda area** $F$. Its second derivative in the self-dual tides therefore has just three diagrams: the direct quadratic Toda area and two crossed first-order exchanges. The resulting rational formula works for arbitrary integer ranks $a,b,c,d\ge2$; it needs no real-field quartic kernels. An important distinction is that the obstruction in the *transverse lapse itself* vanishes. The nonzero balanced response is in the conjugate variable, as expected from the off-diagonal Ernst kinetic term.

## 1. Radial gauge and the exact Hessian

Use $M=1$, $D=x^2-1$, the unit-sphere metric $\Omega$, and $\Delta Y_{jm}=-L_jY_{jm}$ with $L_j=j(j+1)$. Angular integrals below may be averaged throughout. The self-dual background is $w=-1/x$, $t=q^{-1}-x$, $q=F_x/(2F)$, $\gamma=dx^2+F\Omega$, $F=D(1+K)$, $F_{xx}+\Delta\log F=2$. All orders mean formal coefficients, not convergence on the entire exterior.

Set $u=-1/w$ and $P=(u+t)^{-1}$. In the reduced Einstein action $R-2\partial w\cdot\partial t/(1-wt)^2$ the matter term becomes $2\,du\cdot dP+2P^2|du|^2$. Up to a surface term its algebraic equation gives $P=\nabla^2u/(2|du|^2)$ and its on-shell value is $-(\nabla^2u)^2/(2|du|^2)$. This change of coordinates is made on the physical exterior perturbatively near Schwarzschild; no regularity of the disk coordinates on the auxiliary interval is presumed.

Use $u=x$, and use angular diffeomorphisms to make the two-metric conformal to $\Omega$ (there are no sphere moduli). Write

$$\gamma=N^2dx^2+H\Omega_{AB}(dy^A+B^A dx)(dy^B+B^B dx),\quad m=\log N,\quad (CB)_{AB}=D_{(A}B_{B)}-\tfrac12\Omega_{AB}D_CB^C.$$

Here and below $D_A$ and index contractions in $C$ are round-sphere operations. The exact action density after elimination, modulo surface terms and in units of $\sqrt\Omega$, is

$$N(2-\Delta\log H)+N^{-1}\{[H_x-\mathrm{div}(HB)]D_xm-\tfrac12H(D_xm)^2-H|CB|^2\},\qquad D_x=\partial_x-B\cdot d.$$

Indeed, the Einstein radial bulk term is $N\sqrt h[R_h+k^2-k^A{}_B k^B{}_A]$ for $k_{AB}=(h_{AB,x}-\mathcal L_B h_{AB})/(2N)$. Eliminating $P$ subtracts $N\sqrt h(k-D_xm/N)^2/2$: the $k^2$ term cancels, leaving only shear and the indicated cross term. In particular there is no independent trace-trace kinetic term.

Put $H=F e^{\eta\psi}$, $N=e^{\eta\lambda}$, $B=\eta b$. Integration by parts and the background Toda equation give the coefficient of $\eta^2$:', '
$$ Q_F=\int dx\,d\Omega\left[F_{xx}\lambda^2-\tfrac12 F\lambda_x^2-F|Cb|^2+b\cdot(Fd\lambda_x-F_xd\lambda)-\psi(F\lambda_{xx}+\Delta\lambda)\right].\tag{1}$$

The linear term is a boundary variation. In passing from the displayed exact density to (1) the radial quadratic bracket is $[\int (F\psi\lambda_x-F_x\lambda^2/2)d\Omega]$. The Einstein normal-divergence term is cancelled by the radial Einstein boundary term for induced-metric data; the integration eliminating $P$ also has the explicit bracket $[2\int HP/N\,d\Omega]$. Equation (1) is the bulk Hessian for the obstruction calculation, **not** by itself a regulated physical exterior action with all boundary ensembles fixed.

## 2. Linearized field equations on arbitrary $F$

Let $Z=F\psi$ and $j(b)=\mathrm{div}(Fb)$. Variation of (1) gives a triangular system:', '
$$\begin{aligned} F\lambda_{xx}+\Delta\lambda&=0,\\ 2 C^\dagger F C b&=F d\lambda_x-F_xd\lambda,\\ Z_{xx}+\Delta(Z/F)&=R_F[\lambda,b],\\ R_F[\lambda,b]&=2F_{xx}\lambda+(F\lambda_x)_x+\partial_x j(b)+\mathrm{div}(F_x b).\end{aligned}\tag{2}$$

$C^\dagger s=-D^A s_{AB}$ on tracefree tensors. The operator on $b$ is inverted modulo conformal Killing vectors. Its compatibility integrals $\int X\cdot(Fd\lambda_x-F_xd\lambda)$ are constant in $x$ for every conformal Killing field $X$: differentiate, use (2), and use $F_{xx}=2-\Delta\log F$ and conformal covariance of $\Delta$ in two dimensions. Equivalently this is the Green pairing with the Toda Jacobi field $\mathrm{div}(FX)$. The constants vanish at the horizon when $\lambda$ there is angularly constant. We set the free conformal shift to zero. There is no missing tensor propagation equation: the tracefree angular Einstein residual after (2) is divergence-free on the sphere and therefore vanishes (there is no nonzero transverse-traceless sphere tensor). The remaining Ernst equation follows by the contracted Bianchi identity since $du\ne0$. All inversions are coefficientwise near $F=D$.

In this gauge $\delta w=0$, $\delta\gamma_{xx}=2\lambda$, $\delta\gamma_{xA}=F b_A$, $\delta\gamma_{AB}=Z\Omega_{AB}$, and

$$\delta t=-\frac{\psi_x-F^{-1}\mathrm{div}(Fb)-\lambda_x}{2q^2}.$$

Thus setting $\delta w=0$ here does **not** discard an applied opposite Weyl tide: it moves it into the radial metric. In an arbitrary original radial gauge $\lambda=\delta\gamma_{xx}/2-(x^2\delta w)_x$ in dimensionless units. In Gaussian radial gauge one reconstructs $x^2\delta w$ by a primitive of $-\lambda$. Neither a gauge-dependent raw $w$ tail nor the original $t$ reconstruction alone defines a Wilson coefficient.

In fact $U=\Delta\lambda$ solves the *homogeneous* Toda Jacobi equation $U_{xx}+\Delta(U/F)=0$. Obtain it by differentiating the known polynomial Toda solution in the corresponding growing tide, then invert $\Delta$ on the angular mean-free part. The missing scalar mean satisfies $\langle\lambda\rangle_{xx}=-\langle U/F\rangle$. In the interior polynomial prescription we choose the homogeneous affine mean so that $\lambda(\pm1)=0$; no independent mass, NUT, center, or spin tide is inserted. For example for a unit rank-$c$ opposite tide use $U=-L_c(L_c-2)\partial_{W_c}F/2$ at the specified self-dual background (the same harmonic in the tangent). All $U$ are divisible by $D$, so the mean primitive and $\lambda$ are polynomial coefficientwise. The affine target/normalization directions are not independent rank-$\ge2$ tidal data.

More explicitly $P_j=D\partial_x^2-L_j$ has regular modes $e_n\propto D P_n^{\prime}(x)$ ($P_n$ a Legendre polynomial), $P_j e_n=(L_n-L_j)e_n$. At background order $p$, $P_j\lambda_{p,j}=-[\sum_{i=1}^p F_i\lambda_{p-i,xx}]_j$. Its resonance test against $e_j$, with weight $1/D$, is **zero** since the tangent construction supplies a polynomial solution. This is the obstruction test for the transverse $\delta w$ sector; it is not the balanced quartic Love coefficient.

## 3. Generating pairing and the next order

For a second applied opposite tide let $\beta,b_\beta$ solve the first two equations of (2). The Lagrange identity of the last equation is

$$\left[\int d\Omega\{\beta Z_x-\beta_xZ-\beta F\lambda_x-\beta j(b)\}\right]_{-1}^{1}=\mathcal I_F(\lambda,\beta),$$
$$\mathcal I_F(\lambda,\beta)=\int_{-1}^{1} dx\int d\Omega\,[2F_{xx}\lambda\beta-F\lambda_x\beta_x+2F Cb:C b_\beta].\tag{3}$$

This is twice the polarized quadratic bulk form (1) on the lapse and vector constraints. The last term follows from integrating the shift constraint once; its sign is fixed. For $Z$ divisible by $D$ and regular, the left boundary bracket vanishes. At an obstructed order interpret the bracket as the boundary Wronskian/limit, not as the difference of two smooth polynomials. The integration over $[-1,1]$ is the auxiliary polynomial Fredholm test: only $x=1$ is the exterior black-hole horizon. In the fixed subtraction/normalization convention its Taylor coefficients give the two-opposite-leg obstruction kernel. In particular the quartic Wilson term below is $-1/8$ times the polarized fourth bulk derivative, with the repeated-slot factorials removed. This normalization follows from the real-field kinetic coefficient $-2$ (bulk scalar variation is four times the radial residual), the source sign, and the angular-average Wilson normalization $A/(2\prod m!)$.

In particular, for modal labels $i,j$ and lapse solutions $s_i[F]$ of unit growing opposite amplitude, a generating functional in the **auxiliary matching prescription** is $\Gamma^{\rm aux}_{[2]}=\tfrac12\sum_{ij}\bar W_i\mathscr K_{ij}[W]\bar W_j$, with $\mathscr K_{ij}[W]=-\mathcal I_{F[W]}(s_i,s_j)/8$ in the angular-average convention (mass factors stripped). Its $W$-derivatives automatically include the dependence of both lapse and shift solutions on $F$.

Writing $F_0=D$, the precise equation sourcing $W^3\bar W$ in the conjugate field is

$$ Z_{3,xx}+\Delta(Z_3/D)=[R_F]_3-\Delta\!\sum_{i=1}^3 [F^{-1}]_i Z_{3-i},\qquad D\lambda_{3,xx}+\Delta\lambda_3=-\sum_{i=1}^3 F_i\lambda_{3-i,xx}. \tag{4}$$

Here $[F^{-1}]_{1,2,3}=D^{-1}(-K_1,\ K_1^2-K_2,\ -K_1^3+2K_1K_2-K_3)$, and (2) supplies $b_3$ by the same layered inversion. Testing with a further opposite leg gives the order-$W^3\bar W^2$ projection $[\mathcal I_F]_3$. This test has an additional parity: a polarized $F$ coefficient is radially $(-1)^{\sum_W(\ell_i-1)}$; a lapse carries the extra factor $(-1)^{\ell_{\rm opp}-1}$, and its shift a further minus. The two shifts occur together. Consequently at order $p$ the integrand in (3) has radial parity $(-1)^{\sum_{\rm all}\ell_i-(p+2)}$ and angular antipodal parity $(-1)^{\sum_{\rm all}\ell_i}$. For odd $p$, including $p=3$, its **full auxiliary pairing vanishes**. Equation (4) nevertheless has nonzero local sources. Once $Z_2$ contains a lower-order response, the pure $Z_3$ Wronskian is not the entire bracket in (3). Isolating a new physical quintic coefficient in any independently specified matching/regularization scheme requires subtracting those iterations and matching the boundary terms and affine low modes. The parity test is not a claim that the full exterior fourth-order field is polynomial.

## 4. A finite radial formula for every balanced quartic

All slots are polarized before the identical-slot factorial is applied. Let $T_l$ be the monic multiple of $D P_l^{\prime\prime}$ and $k_l$ the polynomial satisfying $D k_l^\prime=-4T_l$, $(L_l-2)k_l=4xk_l^\prime+Dk_l^{\prime\prime}$. A unit $W_a$ varies the area by $A_a=Dk_a/2$ per $Y_a$. A unit $\bar W_c$ at Schwarzschild is represented by the radial triple

$$u_c=-(DT_c)^\prime,\qquad b_c=-T_c,\qquad s_c=k_c/2-2xT_c,$$

multiplying respectively $Y_c,\nabla Y_c,Y_c$ in $(\lambda,b,\psi)$. This follows by applying $x=-1/w$ to the conjugate linear Toda solution; it also solves all three free Euler equations (2). In the direct $ab|cd$ pairing the twice-differentiated area $A_{ab,j}$ solves

$$P_j A_{ab,j}=-L_j D k_ak_b/4,$$

after stripping the projection of $Y_aY_b$. Its monopole is zero, not just orthogonal to the test leg. No independent quadratic tide is added. In the following, $W(A,u)=Au^\prime-A^\prime u$, $g_{ij|k}=(L_i+L_j-L_k)/2$ and $h_{ij|k}=g_{ij|k}(g_{ij|k}-1)-L_iL_j/2$. Integrating the round-sphere Bochner identity gives $g$ for a gradient dot product and $h$ for two tracefree Hessians, relative to the scalar Gaunt factor. The direct bracket, absent for axial parity, is the integral of

$$2A^{\prime\prime}u_cu_d-Au_c^\prime u_d^\prime-2h_{cd|j}Ab_cb_d+g_{cd|j}[b_cW(A,u_d)+b_dW(A,u_c)]-A(s_cu_d^{\prime\prime}+s_du_c^{\prime\prime}),\quad A=A_{ab,j}.\tag{5}$$

For a crossed $ac$ pair write $A=A_a$. On **polar** $j$ set $g=g_{cj|a}$, $h=h_{cj|a}$, and $v=P_j^{-1}(-Au_c^{\prime\prime})$. On **axial** $j$ use $g=1$, $h=g_{cj|a}-1$, $v=0$: the overlap is then the oriented sphere bracket $\epsilon^{AB}D_A Y_aD_BY_c$, not a scalar Gaunt coefficient. Define

$$e=\frac{L_jW(D,v)+gW(A,u_c)-2Ab_c h}{D L_j(L_j-2)},\qquad M_{ac}(z)=2A^{\prime\prime}u_c z-Au_c^\prime z^\prime+g b_c W(A,z)-s_c A z^{\prime\prime}.$$

For $j=0,1$ there is no corresponding invertible vector harmonic: its numerator is identically zero whenever the mode is allowed; set $e=0$, keeping the polar lapse $v$. For polar $j=1$ the ranks are adjacent; for axial $j=1$ they coincide. These are constraints, not continuations of a rational function through its pole. A crossed $ac|bd$ bracket is the integral of

$$ D L_j(L_j-2)e_{ac}e_{bd}+\mathbf 1_{\rm polar}\,[M_{ac}(v_{bd})+M_{bd}(v_{ac})+2D^{\prime\prime}v_{ac}v_{bd}-Dv_{ac}^{\prime}v_{bd}^{\prime}].\tag{6}$$

To derive (6), insert the first-order responses for $ac,bd$ into the polarized Hessian. The free bilinear evaluated on these responses plus the two first variations on opposite responses is the stationary second variation. Their unknown trace multipliers drop out by $P_jv=-Au_c^{\prime\prime}$, and completing the vector square gives the first term. No second-order fluctuation needs to be solved. The scalar inverse in both formulas is finite: decompose the source in $e_n$ and divide each component by $L_n-L_j$. At this order the radial parity of $e_j$ excludes its occurrence; the eigenfunctions vanish at both ends. In particular there is no separate angular TT or propagating axial metric Green function.

Let $I^{(0)},I^{(1)},I^{(2)}$ denote (5), (6) in $ac|bd$, and (6) in $bc|ad$. In the angular-average convention $Q_J=(4\pi)^{-1}\int V_{12}P_J V_{34}$, with the polar or oriented axial product appropriate to each pair, the answer for arbitrary ranks of even sum is

$$ K_J=-\frac{1}{8\prod_{\mathrm{chirality},l} m_l!}\sum_{p=0}^2\sum_j X^{(p)}_{jJ} I^{(p)}_j.\tag{7}$$

Here $X^{(0)}_{jJ}=\delta_{jJ}$, and $X^{(1,2)}$ are the usual reduced-harmonic $6j$ crossings with the ordered pair conventions just given. Odd total rank vanishes by parity. Formula (7) is a general finite spectral expression, not a reconstruction from a table. Compared with projecting eight real species assignments, there is one direct polynomial Toda response and only two mixed constraint exchanges, with no primitive real four-field contact. The direct quadratic metric has no lapse or axial shear in the self-dual gauge. This does **not** eliminate the two crossed lapse/shift exchanges. For example $22|22$ has a nonzero crossed polar $j=0$ integral $-9728/105$ even though this mode has no shift.

## 5. What cancels in the quadrupole families?

For two background quadrupoles $A_2=-2xD$. Per polarized angular product the three direct quadratic $A_{22,j}/D$, for $j=0,2,4$, are $0,\ -4x^2+2,\ 10x^2-10/9$. The crossed source acts by multiplication by $x$ on $D P_l^\prime$. Thus its polar lapse populates only radial degrees $l-1,l+1$, independent of the exchanged angular spin. The axial current reduces to $-2D[DT_l^\prime+(L_j-4)xT_l]$. In particular the entire radial computation here is a **finite band**, not a cancellation between separately computed degree-four real brackets. For example, with $\beta_l=(l^2-4)/[(2l-1)(2l+1)]$, the expression in square brackets is $(L_j+l-4)T_{l+1}+\beta_l(L_j-l-5)T_{l-1}$, so the axial exchange is a single $4\int D(\cdots)_c(\cdots)_d/[L_j(L_j-2)]$. The polar exchange is genuine as well.

The remaining cancellation is easiest to see *after recoupling*. Let $N_l=\int T_l^2$. For the even direct channels define effective coefficients by $K_J/N_{l+\delta}=2\sum_n X^{(1)}_{nJ}c_n$; the basis on the right consists of **crossed axial angular invariants**, not just the bare axial diagrams of (6). The finite-band sums give:', '
* For $\delta=0$, $l\ge3$, let $L=l(l+1)$ and $d_L=(4L-15)(4L-3)$. The only weights are $c_{l-1}=35(l+2)/(2d_L)$ and $c_{l+1}=-35(l-1)/(2d_L)$. Their singlet crossings are $3l(l+1)(l-1)/(2l+1)$ and $3l(l+1)(l+2)/(2l+1)$: the two products cancel exactly. The other projections give $K_2/N_l=945(L-2)/(2d_L)$ and $K_4/N_l=-350/[3(4L-3)]$.
* For $\delta=2$, $l\ge2$, put $y=l(l+3)$. Only one crossed axial spin, $n=l+1$, is common to the pairs. Its weight is $35/[y(4y-7)]$, and its two crossings are $3y$ and $-(4y-7)$. Hence $K_2/N_{l+2}=210/(4y-7)$ and $K_4/N_{l+2}=-70/y$. The constant numerators are precisely the cancellation of one of the two factors in this common weight.

These weights include the direct and polar pieces, not just (6) in axial channels. Absence of the direct $j=0$ Toda response is **necessary to omit that diagram but insufficient to explain the total singlet**. At $22|33$ the polar and axial parts of a single crossed projection onto $J=0$ are $+10496/3465$ and $-10496/3465$. At the exceptional $22|22$, the same projections are $4096/105$ and $-512/105$: they do not cancel, and $K_0=-32/15$, despite exactly the same vanishing direct monopole. One must not extrapolate the diagonal formula to $l=2$.

Three other examples isolate different mechanisms:

* **$23|34$, $J=1$.** This direct pair is polar, not axial. In units $512/1576575$ before Wilson normalization, the direct term is $-1216$, and the polar/axial parts of the two crossed terms are $(2759,-849)$ and $(611,-1305)$. The net polar $2154$ cancels the net axial $-2154$. No dipole selection rule sets the individual terms to zero.
* **$22|26$.** Only $J=4$ is allowed. The direct and two crossed raw brackets are $(262144,-131072,-131072)/297297$. Thus the entire invariant is zero, not the individual Toda diagrams. Equivalently, integrating the rank-six derivatives onto the low legs leaves $\int T_6 D[(25564/45)x^2+2444/9]dx=0$: monic $T_6/D$ is orthogonal to degrees below four with the weight $D^2$. In contrast the direct integrand alone retains a degree-four term and is not orthogonal.
* **Pure electric $2233$ versus balanced $22|33$.** Distinguish the direct $22|33$ spin from the *crossed misalignment-square* spin $2$ or $4$ of the $2|3$ product. Use the normalization in which the squared-channel contribution is $2\sum_n X_{nJ}^{(1)}c_n$, here without division by $N_3$. The single balanced $22|33$ ordering has weights $(8/891,-16/4455)$, both nonzero. Setting $B=0$ adds its conjugate and the distinct $23|23$ ordering. Reexpressed in the same square basis, the latter contributes $(-16/891,944/22275)$. The net is therefore $(0,784/22275)$ in the pure-electric **Wilson** coefficient. The absent crossed spin-two square is an orientation cancellation, not a vanishing direct $J=2$ coefficient and not a forbidden spin.

## 6. Exact checks and domain of the family proof

The family calculation uses no fit in the rank. Strip the monic constant from $T_n=D P_n^{\prime\prime}$; its associated lapse is then $-(L_n-2)D P_n^\prime$ and its radial derivative is $-(L_n-2)L_nP_n$. Strip a common $D$ from each integrand in (5)–(6). The remaining two high profiles are $P_{l+i}$ or $P_{l+i}^\prime$, with a bounded polynomial multiplier in $x$. Multiplication by $x$ is tridiagonal in either basis:

$$xP_n=\frac{(n+1)P_{n+1}+nP_{n-1}}{2n+1},\qquad xP_n^\prime=\frac{nP_{n+1}^\prime+(n+1)P_{n-1}^\prime}{2n+1}.$$

Use $D P_n^\prime=n(xP_n-P_{n-1})$ for mixed products, ordinary Legendre orthogonality for two undifferentiated profiles, and $\int D P_m^\prime P_n^\prime=-2L_n\delta_{mn}/(2n+1)$ for two differentiated profiles. Together with the bounded Racah sum these are identities over $\mathbb Q(l)$. In particular the singlet cancellation and the cancellations in the numerators in section 5 are exact rational identities, not conjectures from the low-rank table. Ranks low enough to encounter the ends of the recurrence or a conformal Killing mode are also evaluated directly, including the exceptional $22|22$.

From the project directory run:

```sh
python -B verification/sec4_toda_mhv_hessian.py
```

The verifier checks (1) from the off-shell density with arbitrary local quadratic jets in SymRS (including the Toda residual and both total derivatives), the free field equations, singular and regular mixed constraint blocks, the 44 common spin entries in the ten ordered sectors $22|22$, $22|24$, $22|33$, $23|23$, $22|26$, $22|35$, $22|44$, $23|34$, $33|33$, $23|45$, and the two symbolic families plus their finite base cases. As a higher-rank control, the $23|45$ coefficients for $J=1,2,3,4,5$ are $(0,128/405405,512/9009,-128/1216215,-2048/45045)$.
