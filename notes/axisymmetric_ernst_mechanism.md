# Coaxial Schwarzschild tides: a polynomial Ernst dressing and the balanced Toda Hessian

**Results.** In stationary **vacuum** gravity, arbitrary finite coaxial gravitoelectric and gravitomagnetic data admit a formal polynomial Ernst solution at every amplitude order, including all resonances. This is not an Einstein–Maxwell theorem. A polynomial solution need not be a black hole with two smooth exterior axes: there is one force-balance condition. In particular the proposed mixed quadrupole–octupole seed fails it already at first order. There is no NUT charge or Komar spin on the polynomial branch. Independently, the **matched Toda Hessian itself** vanishes on four coaxial legs of arbitrary ranks and chirality ordering. The isolated opposite-chirality quadrupole Hessian is indefinite. The physical electric and magnetic blocks admit a two-square angular norm only after the signed radial diagrams have been combined; magnetic-probe axial exchange is strictly negative. Here and below “all orders” means formal series at fixed finite tidal data, not convergence on the unbounded exterior.

## 1. Polynomial Ernst theorem

Set $D=x^2-1$, $S=1-u^2$, $f_0=(x-1)/(x+1)$, $z=xu$, $\rho^2=DS$, in mass units. Write $f=f_0 H$, $H=1+P$, $\Omega=f_0 Q=(x-1)^2 R$, where $\mathcal E=f+i\Omega$ and $Q=DR$. A norm on the target below is bilinear under complexification. Put $Lh=(D h_x)_x+(S h_u)_u$ and $[h,k]=D h_xk_x+S h_uk_u$. The real and imaginary Ernst equations, after removing the background, are exactly

$$ H LP-[P,P]+[Q,Q]+4Q(Q_x+R)=0,\qquad H L_2R-2(P_xQ_x+S P_u R_u)-4R P_x=0, $$

where $L_2R=D R_{xx}+6xR_x+6R+(S R_u)_u$. The second equation is the stated imaginary equation divided by $D$. This is an equation on the entire polynomial ring, not an assertion of physical regularity at a second horizon.

**Theorem.** For arbitrary finite linear combinations of $P_j(x)P_j(u)$ in $P_1$ and $P_j''(x)P_j(u)$ in $R_1$ ($j\ge2$ for the latter), there exist $P_n,R_n\in\mathbb C[x,u]$ for every $n$. Every higher-order free polynomial mode may be prescribed, in particular set to zero. At an amplitude monomial with incoming ranks $j_i$, $\deg_x P_n,\deg_x Q_n\le\sum_i j_i$ in the no-added-tide convention. In the product basis $P_k(x)P_j(u)$ or $P_k''(x)P_j(u)$ the two linear operators have eigenvalues $k(k+1)-j(j+1)$. Thus the theorem kills **every diagonal source projection**, not just the large-radius logarithm. The outer rod is $x=1$; $x=-1$ is an auxiliary algebraic endpoint.

### A formal two-sheet factorization (and proof that it solves Ernst)

Introduce $w=z+\rho(t^{-1}-t)/2$; here $w$ is a **spectral parameter only**, not an Ernst disk variable. Let $A^\#(t)=A(-1/t)^T$, $k_\pm=(x\mp1)(1+u)$, $d_\pm(t)=1-\rho t/k_\pm$. Since $w\mp1=k_\pm d_\pm(t)d_\pm(-1/t)/2$, setting

$$ V=\operatorname{diag}(v,v^{-1}),\quad v=\sqrt{f_0}\,d_+/d_-,\qquad M_0(w)=V^\# V=\operatorname{diag}((w-1)/(w+1),(w+1)/(w-1)) $$

factors the background. Take $g(w)=1+O(\varepsilon)$, $a(w)=O(\varepsilon)$ arbitrary formal series with polynomial coefficients, and $G(w)=\left(\begin{smallmatrix}g&(w+1)^2a\\0&g^{-1}\end{smallmatrix}\right)$. This seemingly asymmetric triangular dressing already spans both tides. The key pole cancellation is

$$ C=VGV^{-1}=\begin{pmatrix}g(w)&A^2 a(w)\\0&g(w)^{-1}\end{pmatrix},\qquad A=u\sqrt D+\tfrac{\sqrt S}{2}[(x-1)t^{-1}-(x+1)t]. $$

At each order $C$ is Laurent polynomial in $t$. Even modes have coefficients in $\mathbb C[x,u]$ and odd modes have one factored $\rho=\sqrt D\sqrt S$ times such a coefficient. This rule is preserved by multiplication, $\#$ and projection onto powers of $t$. Split $C^\# C=L_-R_+$, where $L_-(\infty)=I$ contains only strictly negative corrections and $R_+$ has no negative powers. This split exists uniquely: at each order subtract already known lower-order products, and give the negative and nonnegative modes to the two factors respectively. By uniqueness, $C^\#C=B^\# H_* B$, with $H_*=R_+(0)=H_*^T$, $B=H_*^{-1}R_+$, $B(0)=I$; taking determinants likewise gives $\det H_*=1$. In particular $H_*$ has polynomial entries. At $x=1$ the off-diagonal $12$ of $C$ is a constant times $t^2$, and the diagonals are constant in $t$; at $x=-1$ replace $t^2$ by $t^{-2}$. Matrices with constant diagonals and opposite such exponents in their two off-diagonals form a subalgebra preserved by $\#$ and splitting. The constant term $H_{*12}$ therefore vanishes at **both** endpoints.

Set $V_b=V(0)$ and $M=V_b^T H_*V_b=\left(\begin{smallmatrix}f+\Omega^2/f&\Omega/f\\\Omega/f&1/f\end{smallmatrix}\right)$. Thus

$$ H=1/H_{*22},\qquad Q=H_{*12}/H_{*22}\in D\,\mathbb C[x,u][[\varepsilon]]. $$

For completeness, the factorization is not an appeal to integrability without a reconstruction theorem. The dressed monodromy is $G^T M_0(w)G=Y^\# M Y$ with $Y=V_b^{-1} B V$, $Y(0)=I$. Differentiate at fixed $w$ using the commuting derivatives

$$ D_z=\partial_z+\frac{2t^2}{\rho(1+t^2)}\partial_t,\qquad D_\rho=\partial_\rho+\frac{t(1-t^2)}{\rho(1+t^2)}\partial_t. $$

Put $J_i=(D_iY)Y^{-1}$ and $K_i=M^{-1}\partial_i M$. At finite $t$ the only possible poles of $J_i$ are simple poles at $t=\pm i$: the logarithmic derivatives of $d_\pm$ have no poles at their moving zeros because these lie at fixed $w=\pm1$ (use the displayed factorization of $w\mp1$ on a generic exterior patch). All $B,B^{-1}$ corrections are polynomials in $t$. Moreover $J_i(0)=0$ and differentiating the monodromy gives $J_i^\# M+M_i+M J_i=0$, so $J_i(\infty)=-K_i$. At either pole the singular parts satisfy $J_\rho=-t J_z$ by the two derivative formulas. These three conditions fix

$$ J_z=\frac{tK_\rho-t^2 K_z}{1+t^2},\qquad J_\rho=\frac{-tK_z-t^2 K_\rho}{1+t^2}. $$

The $t^1$ coefficient of flatness $D_z J_\rho-D_\rho J_z-[J_z,J_\rho]=0$ is $\partial_zK_z+\rho^{-1}\partial_\rho(\rho K_\rho)=0$, precisely the symmetric-matrix Ernst equation. The identities extend algebraically; no global contour, convergence of an infinite soliton expansion, or regular disk chart on the auxiliary interval is required.

On the upper axis $u=1$, $w=x$ and $A^2=D$. To first order $g=1+p$ gives $P(x,1)=2p(x)$, $Q(x,1)=D a(x)$. The diagonal product bases above show that axis traces determine polynomial solutions of the **linear** equations uniquely. Choosing $2p=P_j$ or $a=P_j''$ gives the asserted independent modes. Adding $p_n,a_n$ changes the order-$n$ solution by precisely the same surjective linear map, without changing lower orders. This proves the normalization and obstruction claims. For the degree bound, give $\sqrt D$ degree one in $x$; the coefficients of $w$ and $A$ have degree at most one. A rank-$j$ insertion hence costs at most $j$ in degree, all products add degrees, projections never raise them. A compensating kernel at the same order satisfies the same bound.

## 2. Axis, twist, mass, spin and the black-hole horizon

Use $ds^2=-f(dt-\omega d\phi)^2+f^{-1}[e^{2\gamma}(d\rho^2+dz^2)+\rho^2d\phi^2]$. Here $\omega$ is a shift, not the twist scalar $\Omega$. The twist duality, in one orientation, reads

$$ \omega_u=D\Omega_x/f^2=(x+1)^3[2R+(x-1)R_x]/H^2,\qquad \omega_x=-S\Omega_u/f^2=-S(x+1)^2 R_u/H^2. $$

Their closure is the imaginary Ernst equation. Integrate the second formula from $x=-1$ with zero constant; the first holds there and hence everywhere. Then $\omega=(x+1)^3 S\times$ a formal polynomial. The two exterior axes have the same shift (zero in this single chart); the densitized flux $\int_{-1}^{1}D\Omega_x/f^2\,du=0$ on every section. **The requested pointwise horizon integrand is generally undefined**: $\Omega_x/f^2\sim8R(1,u)/[(x-1)H(1,u)^2]$. Its integral at each $x>1$ is exactly zero and thus has limit zero; one may not integrate the pointwise limit. For example $B_2$ already has nonzero $R(1,u)$ of both signs.

Let $C_g=\gamma-\tfrac12\log[D/(x^2-u^2)]$, $A_0=\log H$, and write $T_{ij}=(f_i f_j+\Omega_i\Omega_j)/f^2$. The Weyl metric quadratures are

$$ 4(x^2-u^2)\gamma_x=S[xD T_{xx}-xS T_{uu}-2uD T_{xu}],\quad 4(x^2-u^2)\gamma_u=D[uD T_{xx}-uS T_{uu}+2xS T_{xu}]. $$

Subtracting Schwarzschild removes all $D$ poles: $f_x/f=2/D+A_{0,x}$, $f_u/f=A_{0,u}$, and $\Omega_i/f$ are polynomial by orders. The remaining possible poles at $x=\pm u$ cancel too. On $u=\pm x$, the wave-map form of Ernst gives $\nabla_{\partial_x\pm\partial_u}[D(\partial_x\mp\partial_u)(f,\Omega)]=0$ in the target metric $f^{-2}(df^2+d\Omega^2)$. This follows by expanding the divergence equation on the characteristic, where $S=-D$. Its constant squared norm is $4$, by evaluating the limit at $x=1$: the scaled logarithmic derivative tends to $2$ and the scaled twist derivative to zero. This is exactly the Schwarzschild norm; it sets both differences of quadrature numerators to zero at each characteristic. Both $C_g$ derivatives and their primitive are consequently polynomial; their closure follows from Ernst. No Weyl-coordinate focal singularity has been assumed away.

On each exterior axis $C_{g,x}=0$. Normalize the azimuthal period to $2\pi$ and set $C_g=0$ on the north axis. On $x=1$ the quadrature gives $C_{g,u}=A_{0,u}$, hence $C_g=A_0-A_0(1,1)$ there. On $x=-1$ one has $C_{g,u}=-A_{0,u}$. The **necessary and sufficient force-balance condition** for smooth north and south exterior axes is

$$ H(1,1)=H(1,-1). $$

Indeed the circumference/proper-radius ratio at the south axis is $2\pi e^{-C_g(1,-1)}$. Along the horizon $C_g-A_0$ is constant, not generally zero. In coordinates $dt=dv-e^{-A_0(1,1)} f_0^{-1} dx$ the radial pole cancels, $g_{vx}$ is finite and nonzero, and all other coefficients are regular at $x=1$ off the poles. The axis factors in $\omega$ and the balance condition give smooth poles too. The generator is $\partial_v$ with zero horizon angular velocity; the local frame-dragging profile need not vanish. This statement concerns a regular nondegenerate Killing horizon in the perturbative exterior, not asymptotic flatness of growing tides.

There is also no hidden angular-momentum integration constant. In the above signs the axial Komar surface integrand, up to a common constant, is

$$ (2x-2D f_x/f)\omega -D\omega_x-f^2\omega^2\omega_x/S. $$

It equals $D(g^{tt}\partial_xg_{t\phi}+g^{t\phi}\partial_x g_{\phi\phi})$, is polynomial, and vanishes at $x=-1$. Vacuum Komar conservation makes its angular integral independent of $x$ in the exterior (the complementary axis boundary term vanishes by the factor $S$ in $\omega$, also for a static conical deficit). Polynomial continuation therefore makes that constant zero. At $x=1$ this gives $\int\omega(1,u)du=0$, stronger than zero axis jump. The time-Komar integrand is proportional to $-D f_x/f-f^2\omega\omega_x/S$ and equals $-2$ at the horizon: the background mass is fixed by the rod length. These are formal local charges in a tidal geometry. A separate Kerr, NUT, or string solution is not constrained by this branch.

**Seeds.** With monic $T_j\propto D P_j''$, direct Fredholm inversion through $n=6$ gives zero obstructions for $E_2+B_2$, $E_2+B_3$, and the stated $E_2+3E_3+B_2+2B_3$. The first two pass balance at every checked order (also by reflection, possibly combined with twist reversal). The last has $H_N-H_S=6\varepsilon+O(\varepsilon^2)$ and so a conical defect despite its polynomial coefficients and zero NUT/spin. One may impose balance as a constraint or adjust a homogeneous electric dipole order by order (its north–south jump is $2$ per unit coefficient); this is an external acceleration/balance choice, not a proof of regularity with the original prescribed low modes. In the dressing, choosing $g(1)=g(-1)$ as formal series balances the rod since the two axis values there have $H=g(\pm1)^2$. More restrictive normalizations, e.g. $g(1)=g(-1)=1$, are also possible.

## 3. What the polynomial theorem does and does not match

At $R=Mx$, a rank-$j$ growing input carries $M^j$. The degree bound yields finite polynomials in $R$ at nonnegative mass powers for the two tidal Fermi scalars, e.g. $\phi-\phi_0=\tfrac12\log H+\tfrac14\log(1+(\Omega/f)^2)$, $\beta=-\tfrac12\operatorname{arsinh}(\Omega/f)$ in the indicated twist convention. Inverting the center-expanded flat Poisson equation for these scalars with **no localized STF multipole** selects this polynomial particular solution up to imposed growing terms: each angular polynomial coefficient is bounded at $R=0$ with bounded radial derivative, its flat Laplacian is at worst $O(R^{-2})$ and locally integrable, and its distributional integration-by-parts surface terms vanish. A homogeneous $R^{-j-1}Y_{j0}$ instead carries a derivative of a delta in its Laplacian. This is one explicit four-dimensional no-contact convention in these variables, not a calculation in an independently stipulated regulator.

In particular do not count raw inverse powers of $f_0H$, disk variables or a reconstructed metric as contacts. In a mass-reflection-covariant scalar matching scheme an analytic minimal term of mass power $k$ at tide order $n$ obeys $n+k$ odd. In an allowed even-total-rank channel the candidate decaying scalar has $k=\sum j_i+j_{\rm out}+1$ odd: minimal contamination at that exponent is forbidden at **odd** response order, allowed at **even** order. Lower vertices, source redefinitions and changes of nonlinear variables must still be treated in the same scheme. A concrete illustration in the self-dual radial gauge is the forced $-x^{-3}P_2/14$ term at second order for $K_1=xP_2$ in the reconstructed disk coordinate. The generic Weyl variables need not share the raw radial parity of a self-dual Toda disk variable. We do **not** infer that finite even-order Wilson coefficients in any dimensional prescription vanish merely from this polynomiality. The next proof establishes the cubic result directly in the repository's own Hessian normalization, without equating two gauges' surface terms.

## 4. A direct, all-rank coaxial zero of the Toda Hessian

**Claim.** In the auxiliary polynomial Green-pairing convention of the transverse Toda Hessian, $\mathcal L_{2,2}(W(\theta),\bar W(\theta))=0$ identically for *independently polarized* coaxial profiles. This section does not require the unbalanced real seed of §2 to represent a regular isolated hole. It constructs a regular transverse solution in the actual Toda radial/conformal gauge.

**Self-dual Weyl background.** Denote the undistorted prolate coordinates by $(\xi,\eta)$ and $D_0=\xi^2-1$, $p_0=1-\eta^2$. Thus $\rho^2=D_0p_0$, $z=\xi\eta$. Let $B(\rho^2,z)$ be a finite sum of flat three-dimensional axisymmetric harmonic polynomials and take its stream function $A_\rho=\rho B_z$, $A_z=-\rho B_\rho$, $A(0,z)=0$. Then $A$ is $\rho^2$ times a polynomial. Define

$$ X=\xi+A,\quad h=\operatorname{artanh}\eta+B,\quad y=\tanh h,\quad G=\rho^2=(1-y^2)F. $$

Because $X_\rho=\rho h_z$ and $X_z=-\rho h_\rho$, the self-dual three-metric is $dX^2+G(dh^2+d\phi^2)=|\nabla X|^2(d\rho^2+dz^2)+\rho^2 d\phi^2$. Here and below $\nabla$ in Weyl coordinates is the Euclidean two-gradient. The inverse coordinate relations give $z_X=y-(1-y^2)F_y/(2F)$, $z_y=F_X/2$; their integrability gives the Toda equation $F_{XX}+\Delta_{S^2}\log F=2$. Both coordinate maps and their inverses are formal polynomials about the identity: $y=(\eta+\tanh B)/(1+\eta\tanh B)$, $X-\xi$ is divisible by $D_0$, and $y-\eta$ by $p_0$. Thus $F$ is divisible by $D_X=X^2-1$ with polynomial coefficients; explicitly $F=D_0(\cosh B+\eta\sinh B)^2$ before inversion. At rank $a$ choose the axis trace $B(0,z)=-P_a'(z)/4$. The linear variation $F_1/D_X=2\eta B-2\xi A/D_0$ is $-P_a'(\xi)P_a(\eta)/2$: both solve linearized Toda and their upper-axis polynomials agree. These modes span the coaxial self-dual inputs up to an immaterial nonzero rank normalization.

**Opposite-chirality scalar.** Use the radial Ernst coordinate $U=-1/w_{\rm disk}$, not the spectral parameter of §1. The reduced matter action after eliminating its algebraic conjugate has Weyl density $-\rho(\Delta_3 U)^2/(2|\nabla U|^2)$. Put $\mathscr L=\partial_\rho^2-\rho^{-1}\partial_\rho+\partial_z^2$. Replacing $\Delta_3$ by $\mathscr L$ in that square changes the density by exactly $-2[\partial_\rho\log|\nabla U|+\partial_z\arg(U_\rho+iU_z)]$. This is a local differential identity continued algebraically for complex jets; no equality of *integrated* boundary actions is assumed. The gravitational Weyl conformal factor does not enter the scalar equation. Since $\mathscr L X=0$, a transverse $U=X+\delta V$ obeys

$$ \mathscr L V=|\nabla X|^2 f_*,\qquad \Delta_5 f_*=0,\quad \Delta_5=\partial_\rho^2+3\rho^{-1}\partial_\rho+\partial_z^2. $$

Indeed the adjoint of $\mathscr L$ in the flat meridional measure applied to $\rho f_*$ is $\rho\Delta_5 f_*$. Choose the polynomial harmonic lift with trace $f_*(0,z)=P_c(z)$ at the second rank $c$. Every polynomial axis trace has a unique such lift regular in $s=\rho^2$: $\Delta_j=4s\partial_s^2+2(j-1)\partial_s+\partial_z^2$, which recursively fixes the coefficients in $s$.

Here is a **polynomial right inverse at all needed background orders**. In the following free/mixed/quadratic orders count powers of $B$, not the transverse amplitude. Write $L_c=c(c+1)$.

1. At order zero take $V_0=D_0^2 P_c''(\xi)P_c(\eta)/[L_c(L_c-2)]$. In prolate coordinates $(\xi^2-\eta^2)\mathscr L=D_0\partial_{\xi\xi}+p_0\partial_{\eta\eta}$. Acting on $V_0$ gives $D_0 f_*$: by $(D_0^2P_c'')''=L_c(L_c-2)P_c$, the required lift is $P_c(\xi)P_c(\eta)-T(\xi)T(\eta)/[L_c(L_c-2)]$, $T(v)=(v^2-1)P_c''(v)$. This is a polynomial in $\rho^2,z$ by symmetric parity ($\xi^2+\eta^2=1+z^2+\rho^2$). To check $\Delta_5 f_*=0$ at arbitrary $c$, let $\mathcal B=(v^2-1)\partial_v^2+4v\partial_v$; $\mathcal B P_c=2L_c P_c-T$, $\mathcal B T=L_c(L_c-2)P_c-2T$. The prolate numerator is $\mathcal B_\xi-\mathcal B_\eta$, which annihilates this combination. The double primitive vanishes with its first radial derivative at both ends.
2. At order one the prolate source is $2D_0 A_\xi f_*$. It is divisible by $D_0 p_0$. A rank-$a$ stream has parity $(-1)^a$ separately in $\xi,\eta$ and $f_*$ has $(-1)^c$ in both; hence the source has **opposite** parities in the two variables. Expand it in $D_0P_i'(\xi)p_0P_j'(\eta)$; the eigenvalue $L_i-L_j$ cannot vanish. This supplies $V_1$ divisible by $D_0p_0$.
3. At order two the Weyl source is $|\nabla A|^2 f_*$, divisible by $\rho^2$ in $\mathbb C[\rho^2,z]$. Set $V_2=\rho^2 v$; then $\mathscr L V_2=\rho^2\Delta_5 v$. Every polynomial on the right has a polynomial $\Delta_5$ inverse: integrate twice in $z$ and correct the error of lower $\rho^2$ degree until it terminates. Polarization gives the same result for two distinct streams. There are no larger powers in $|\nabla X|^2 f_*$ when $B$ and $f_*$ are held linear in their own amplitudes.

**Return to the Hessian variables (the boundary step).** Write the metric as $e^{2k}(d\rho^2+dz^2)+\rho^2 d\phi^2$ and let $s_*=\delta k-\delta\log|\nabla U|$ at $U=X$. The linear Weyl quadratures, after imposing the scalar equation, reduce to

$$ ds_*=-f_*dX-\frac{\rho}{2}[(X_\rho f_{*,\rho}-X_z f_{*,z})d\rho+(X_\rho f_{*,z}+X_z f_{*,\rho})dz],\quad s_{*,X}=-f_*-\rho f_{*,\rho}/2,\quad s_{*,y}=-F f_{*,z}/2. $$

For example these follow from $k_\rho=-\rho[U_\rho P_\rho-U_z P_z+P^2(U_\rho^2-U_z^2)]$, $k_z=-\rho[U_\rho P_z+U_zP_\rho+2P^2 U_\rho U_z]$ for the conjugate $P=\Delta_3U/(2|\nabla U|^2)$, not the lapse perturbation in §1. Closure follows from $\mathscr L X=0$, $\Delta_5 f_*=0$. Thus $s_*$ is polynomial in $(X,y)$ and constant on each of $X=\pm1$. Their difference is $-\int_{-1}^1P_c(z)dz=0$ on the upper axis. Fix that common constant to zero.

Restore conformal radial coordinates by $X'=X+\delta V$, $h'=h+\delta H_c$, $H_{c,h}=s_*+V_X$. On either axis $s_{*,X}=-P_c(\pm X)$ and $V_{XX}=P_c(\pm X)$ because $V_1,V_2$ vanish there and $V_0$ is the double primitive above. At the rod corner $s_*=V_X=0$. Hence $s_*+V_X$ vanishes on **both** axes, $H_{c,y}=(s_*+V_X)/(1-y^2)$ is polynomial, and the arbitrary angular conformal Killing shift is gauge. In this gauge the lapse is $\lambda=s_*$, the shift is $b^h=-H_{c,X}-V_h/G$ (regular since $D_X\mid V$), and the area variation is

$$ Z=-V F_X-H_c[(1-y^2)F_y-2yF]\in D_X\,\mathbb C[X,y][[B]]. $$

This establishes the endpoint conditions in the *original* Toda Lagrange identity, not in a Weyl action with dropped surface terms. For any second such mode $\beta$, the bracket $[\int(\beta Z_X-\beta_X Z-\beta F\lambda_X-\beta\,\mathrm{div}(Fb))d\Omega]_{-1}^1$ vanishes. Thus the integrated Toda pairing $\mathcal I_F(\lambda,\beta)=0$ on this entire canonical family.

**Why it is the requested cubic coefficient.** At zero background $s_*(X,1)=-D_XP_c'(X)/L_c$, giving precisely a nonzero multiple of the rank-$c$ free lapse: $D_X\lambda_{XX}+\Delta\lambda=0$ and its endpoint/axis traces fix it. For the cubic comparison $F_1,F_2,\lambda_0,\lambda_1$ suffice. At order $B_a B_b$ the area has radial and angular parity $(-1)^{a+b}$; at order $B_a f_c$ the lapse has both parities $(-1)^{a+c}$. These follow from the stream ($A$ has separate parity $a$, $B$ separate parity $a-1$), the displayed inverse-coordinate map and $s_{*,X},s_{*,y}$. A possible homogeneous nonconstant mode $D_XP_j'(X)P_j(y)$ has *opposite* radial and angular parity, so these agree with the zero-free-mode inverses in the Toda kernel. The affine means are fixed by the endpoints; a conformal shift changes no shear. A change of $\lambda_2$ by a free homogeneous lapse pairs to zero against a free physical mode by the same Green identity with its regular $Z_0$. Thus $[\mathcal I_F]_{B_aB_b f_c f_d}=0$ in exactly the prescribed polarized cubic kernel. One should not infer arbitrary higher-vertex Wilson coefficients from a vanishing auxiliary two-opposite-leg functional in a changed normalization.

## 5. Two selection rules without another channel calculation

* **Axisymmetric null mode.** Restrict all rank-$j$ profiles to multiples of $P_j(\cos\theta)$ about one axis. Their complex amplitudes $W_j,\bar W_j$ can be varied independently (or complexify the identity in independent real $E_j,B_j$). The result of §4 vanishes at each labeled bidegree $(ab|cd)$, not just for a sum over species. In particular with one fixed axisymmetric electric quadrupole, the $m=0$ directions of **both** $E_2^2E_\ell^2$ and $E_2^2B_\ell^2$ are null. Axial rotation invariance makes these true Hessian null eigenvectors, not just directions of zero expectation in a nondiagonal form. Which of the remaining eigenvalues vanish requires a sign calculation; the exceptional $\ell=2$ electric block is all zero.
* **Universal stretched zero.** For $d=a+b+c$, $|d-c|=a+b$, so the ordered $ab|cd$ square has just one angular spin $J=a+b$. The overlap of its four coaxial legs is **nonzero**: the leading-coefficient rule for Legendre products gives nonzero coefficient at $P_{a+b}$ in $P_aP_b$, and $\int P_{a+b}P_cP_{a+b+c}\,du$ is nonzero by the same leading-coefficient rule and orthogonality. Consequently each labeled $K_{a+b}(ab|cd)$ is zero. Permuting labels repeats the argument, and taking real and imaginary parts gives every electric, magnetic and mixed assignment; other chiral bidegrees at degree four vanish already by the self-dual theorem. Pure-electric aligned Weyl vanishing (arXiv:2410.10952) tests $W=\bar W$ and cannot separate distinct balanced assignments of the same ranks. Independent aligned gravitoelectric **and** gravitomagnetic data do separate them. Nothing here asserts that each nonstretched $K_J$ vanishes: their aligned *contraction* does.

## 6. Which pieces of the quadrupole Hessian are positive?

Work at fixed $\ell$, with $U=P_2(\mu)$, $\mu=\cos\theta$, and a real probe $V$ of unit angular-average norm in either component at $|m|$. Below are action eigenvalues per $q^2 M^{2\ell+5}$; real Hessian eigenvalues have an additional factor of two. Define $L=\ell(\ell+1)$, $z=m^2$, $d_L=(4L-15)(4L-3)$, $\alpha_n^2=(n^2-z)/(4n^2-1)$, and

$$ t=\frac{L-3z}{4L-3},\quad h=\frac{3[35z^2-5(6L-5)z+3L(L-2)]}{4d_L}. $$

Three sparse angular weight vectors suffice (unlisted entries vanish):

| weights | entries | interpretation |
|---|---|---|
| $q_{0,2,4}$ | $(1/5,2t/7,18h/35)$ | $\langle U^2\Pi_j V^2\rangle$ |
| $p_{\ell-2,\ell,\ell+2}$ | $((9/4)\alpha_\ell^2\alpha_{\ell-1}^2,t^2,(9/4)\alpha_{\ell+1}^2\alpha_{\ell+2}^2)$ | $\|\Pi_j(UV)\|^2$ |
| $o_{\ell-1,\ell+1}$ | $(9z\alpha_\ell^2,9z\alpha_{\ell+1}^2)$ | $\|\Pi_j\{U,V\}\|^2$ |

These follow by applying the two-term $\mu Y_{\ell m}$ recursion; the sphere Poisson bracket is $\{U,V\}=\pm3\mu\partial_\phi V$. In particular the *bare axial* diagrams individually vanish on coaxial legs, but the other diagrams need not.

**The isolated opposite-chirality Hessian is indefinite.** Do not confuse a self-dual background $W_2^2$ tested against two $\bar W_\ell$ modes with the physical real combinations in §6.2. In the $(22|\ell\ell)$ ordering alone, the integrated $J=2,4$ coefficients divided by $N_\ell$ are $945(L-2)/(2d_L)$ and $-350/[3(4L-3)]$, and $K_0=0$ for $\ell\ge3$. Contracting with $q$ gives the particularly simple result

$$ w_{22|\ell\ell}/N_\ell=\frac{315z(3L-1-5z)}{(4L-15)(4L-3)^2}. $$

It is positive at $|m|=1$ and negative at $|m|=\ell$ since $3L-1-5\ell^2=-(2\ell-1)(\ell-1)$. For $\ell=3$ the four normalized values are $(0,14/99,28/99,-14/33)$. Thus **no positive-norm representation of this chiral block exists even on shell**, already on real test profiles. At $\ell=2$ the isolated value divided by $N_2$ is $-z(4z-1)/63$. Only the further placements in the physical $EE$ or $EB$ Hessian give the positive result below.

**Exact native split for every $(\ell,m)$, including 2.** Let $A=(A_0,A_1,A_2)$ be the three radial spin dictionaries for $(22|\ell\ell)$ and $C=(C_0,C_1,C_2)$ those for $(2\ell|2\ell)$, in the unnormalized polarized integrals (5),(6) of `toda_mhv_kernel.md` (`radial_channels`, not the already recoupled Wilson coefficients). These are finite formulas at every rank: solve $(D\partial_x^2-L_j)v=s$ by expanding $s$ in $D P_n'$ and dividing by $L_n-L_j$; integrate the resulting polynomials. A dot below is simply a finite sum over common spin. The components, in order (direct area, polar exchange, axial exchange), are

$$ T_A=(A_0\cdot q,(A_1+A_2)\cdot p,(A_1+A_2)\cdot o),\quad T_C=(C_0\cdot p,C_1\cdot q+C_2\cdot p,-C_2\cdot o), $$
$$ (w_{\rm dir},w_{\rm pol},w_{\rm ax})_S=-(2s T_A+4 T_C)/32,\qquad s=+1\ (EE),\quad s=-1\ (EB). $$

There are two same-group chirality placements and four split placements; the denominator is $8\,2!2!$ when the low and probe slots are polarized before identification, even at $\ell=2$. The minus in $T_C$ is the reversal $\{V,U\}=-\{U,V\}$, not a change of sign of the Green operator. This expression gives the *three functions* without Wigner recoupling and without assigning a part of the total to a diagram by convention after integration.

| $(\ell,|m|)$ | block | direct | polar | axial |
|---|---|---:|---:|---:|
| $(3,0)$ | $EE$ | $50816/4764375$ | $-50816/4764375$ | $0$ |
| $(3,0)$ | $EB$ | $-306304/4764375$ | $306304/4764375$ | $0$ |
| $(2,1)$ | $EE$ | $-64/245$ | $64/245$ | $0$ |
| $(2,1)$ | $EB$ | $-256/147$ | $4672/2205$ | $-128/735$ |

**Sign of the bare axial exchange at all ranks.** For $j=\ell\pm1$, $J=j(j+1)$, define $v_n=(n^2-4)/(4n^2-1)$, $v=v_\ell$, $w=v_{\ell+1}$. On the radial basis $(T_{\ell+1},T_{\ell-1})$ of monic associated Legendre functions the oriented source vectors are

$$ a=-2(J+\ell-4,\ v(J-\ell-5)),\qquad b=2\left[\frac{L-J}{L-2}(\ell+2,-(\ell-1)v)-4(1,v)\right]. $$

They are the two assignments $(2,\ell)$ and $(\ell,2)$ of the current in (6), respectively. For example the reversed unnormalized current is $2c_\ell D^2[(L-J)P_\ell'-4xP_\ell'']$ with $T_\ell=c_\ell D P_\ell''$. The recurrence $xT_n=T_{n+1}+v_nT_{n-1}$, $N_n/N_{n-1}=v_n$, $N_n=\int_{-1}^1 T_n^2 dx$, gives the Gram matrix of $D$ divided by $N_\ell$,

$$ G_r=\begin{pmatrix} w(v_{\ell+2}+w-1)&w\\ w&(v+v_{\ell-1}-1)/v\end{pmatrix}. $$

Thus $w_{\rm ax}/N_\ell=\sum_{j=\ell\pm1}o_j(b-sa)^T G_r a/[8J(J-2)]$ for $\ell\ge3$. The numerator **and** denominator of each canonical rational function $s(b-sa)^TG_r a/[8J(J-2)]$ have positive constant and nonnegative other coefficients in $\ell-3$ (the verifier checks the actual coefficients, not sample signs). Since $o_{\ell+1}>0$ for $m\ne0$, the full axial component is strictly **positive in EE and negative in EB**. At $\ell=2$ the $j=1$ vector is a constraint, not an inverse: $w_{\rm ax}^{EE}=0$, $w_{\rm ax}^{EB}=-16z(9-z)/735$. These facts disprove a sum of nonnegative *native* bulk terms or a termwise nonnegative radial integrand with these on-shell integrals. They do not prove a no-go for every nonlocal or gauge-transformed completion of squares.

**A genuine angular norm after, not before, radial integration.** There is an intermediate result more informative than naming $m^2=L_z^2$. For $\ell\ge3$, let $A_2,A_4$ now denote the two **real, already integrated** Wilson brackets divided by $N_\ell$, before the angular weights and the factor $1/8$. To remove any normalization ambiguity, with $(a,b,c,e)=(-3372,7416,6936,-5976)$ for $EE$ or $(4188,-7704,-5664,19224)$ for $EB$,

$$ A_2=-\frac{2(165L^4-818L^3+aL^2+bL-23760)}{L d_L},\qquad A_4=-\frac{8(5L^4-4L^3+cL^2+eL+34560)}{27L(L-2)(4L-3)}. $$

Use the independently proved coaxial null to eliminate the constant $J=0$ term. The angular action is $N_\ell[2A_2(t-t|_{z=0})/7+18A_4(h-h|_{z=0})/35]/8$. Define

$$ b_1=-\frac{3A_2}{28(4L-3)}-\frac{27(6L-5)A_4}{112d_L},\quad c_+=\frac{[4(\ell+1)^2-1]b_1}{9(\ell+1)^2},\quad c_{\rm rot}=\frac{27A_4}{16d_L}+\frac{b_1}{(\ell+1)^2}. $$

For any superposition $V$ at the fixed rank the *operator quadratic form* is exactly

$$ \boxed{\quad w_S[V]=N_\ell\left(c_+\|\Pi_{\ell+1}\{P_2,V\}\|^2+c_{\rm rot}\|\partial_\phi^2 V\|^2\right).\quad} $$

Indeed the first norm has eigenvalue $o_{\ell+1}$ and the second $z^2$; the angular recursions above prove the identity directly from the two integrated spin moments rather than using the published polynomial $P_S(L)-zR_S(L)$. The rational functions $c_+$ and $c_{\rm rot}$ have positive numerator and denominator coefficients on shifting $\ell=3+v$; for $EE$ divide $c_{\rm rot}$ by $v$ first, since it vanishes at $\ell=3$. This is an exact coefficient-positivity certificate in one rank variable. Consequently the first norm controls *every* nonaxisymmetric mode and both norms kill the axisymmetric mode. At $\ell=3$ in the electric block it reduces to a single projected Poisson-bracket square. The exceptional $\ell=2$ has $w^{EE}=0$, $w^{EB}=64z(4z-1)/945$, positive on each allowed nonzero integer $m$. Positivity thus has an angular operator proof **once the radial integrals are done**. It is not a factorization of the off-shell Toda functional on arbitrary radial profiles; the cancellation and the negative EB axial integral cannot be omitted. Nor does it imply positivity for a triaxial quadrupole or a Hessian mixing different probe ranks.

## Reproduction and verification boundary

Run from the project directory:

```sh
python -B verification/sec4_axisymmetric_ernst.py
```

The program uses SymRS rational-function fields and first-class polynomial rings for the Lax and arbitrary metric jets, the noncommuting loop reconstruction, the independent order-six no-free-tide PDE inversion, fluxes, Komar charges, Weyl quadratures, the cylindrical inverse constructions and all-rank sign certificates. For the numerical ordered channels it calls the existing native Toda radial kernels (whose implementation uses a SymPy polynomial ring), then constructs the angular projections independently; their sums are compared to the independently known physical spectrum. The finite examples test conventions and implementation, not the all-rank or all-orders quantifiers. Two binding details matter: first-class SymRS polynomials expose no public monomial iterator, so the spectral transform traverses their exact expression DAG; polynomial equality is tested by subtraction and zero term count. There is no floating-point fit, new solver dependency, or change to the CAS.

