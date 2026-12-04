# Schwarzschild mixed Love contact in a binary: normalization and circular dynamics

**Result.** With total mass $M=m_1+m_2$, let $S=m_1^9m_2^4+m_2^9m_1^4$, $S_X=S/M^{13}$, and $v_\perp^2=v^2-(\mathbf n\cdot\mathbf v)^2$. In $G=c=1$ the leading stationary mixed contact gives

$$
\delta L=\frac{64}{525}\frac{S}{r^{12}}v_\perp^2,\qquad
\delta E(x)=+\frac{1472}{1575}M S_X x^{13},\qquad
\delta\Psi_{F_N}(x)=-\frac{299}{3990}\frac{S_X}{\nu^2}x^{19/2}.
$$

Here $E$ is the **signed** circular orbital energy (Newtonian $E_N=-M\nu x/2$), $x=(M\Omega)^{2/3}$, $\nu=m_1m_2/M^2$. The positive contact is attractive at fixed angular momentum, but the energy at **fixed observed frequency increases**, not decreases. The phase displayed is the contribution obtained **holding the flux Newtonian**, not a complete 12PN waveform prediction. These are first-order insertions of a specific Wilson operator, not the full point-mass or finite-size binary dynamics.

## 1. Which magnetic tensor entered the matching?

Use a right-handed spatial triad, $\epsilon_{123}=+1$, spacetime signature $(-+++)$, lower-index orientation $\epsilon_{0123}=+1$, left Hodge dual, and curvature $\mathcal R=d\omega+\omega\wedge\omega$. In the local orthonormal rest frame set

$$
E_{ij}=C_{0i0j},\qquad B^{W}_{ij}=({}^* C)_{0i0j}=\tfrac12\epsilon_{ikl}C_{0jkl}.
$$

The superscript $W$ distinguishes this **oriented Weyl tensor** from the STF tensor $B^\beta$ used to label the Fermi–Ernst tidal polynomial. The two are opposite in sign, not different in magnitude. [Parra-Martinez & Podo, *Naturalness of vanishing black-hole tides*](https://arxiv.org/abs/2510.20694) define electric and magnetic operators by contraction with the two worldline velocities. Their [primary source, definitions](</var/tmp/papers/2510.20694/love.tex#L252-L265>) and [appendix, Weyl in twist variables](</var/tmp/papers/2510.20694/love.tex#L608-L626>) give $B^W_{ij}=+\tfrac12\nabla_{\langle i}\nabla_{j\rangle}a+O(h^2)$ in the stationary vacuum linearization. Their [KK ansatz and dualization](</var/tmp/papers/2510.20694/love.tex#L122-L141>) set the *positive* sign of $g_{0i}$ relative to $A_i$.

Our [KK and Fermi definitions](<../paper/main.tex#L64-L79>) are $ds^2=-V(dt-A)^2+V^{-1}\gamma_{ij}dx^idx^j$, $dA=V^{-2} *_\gamma da$, $V=e^{2\phi}/\cosh(2\beta)$, $a=-e^{2\phi}\tanh(2\beta)$. Thus $V=1+2\phi$, $a=-2\beta$, $h_{0i}=A_i$ **to linear order**. The [perturbation solver](<../src/ernst_perturb.py#L1-L14>) evolves $\phi,\beta,\gamma$; its scalar equations alone do not set a four-dimensional dual orientation. [Parra-Martinez & Podo, *Cubic Love numbers of Schwarzschild black holes: symmetry and general multipoles*](https://arxiv.org/abs/2612.04246), in their [worldline matching](https://arxiv.org/abs/2612.04246), define $E_L=\partial_{\langle L\rangle}\phi_{\rm tide}$ and the response $(2\ell-1)!!\,P_L n^L/R^{\ell+1}$ with $P_L=\mathrm{STF}(\partial L/\partial E_L)$. This latter calculation is electric; it supplies no independent magnetic normalization. The [12PN matching](../verification/sec6_12pn_binary_dynamics.py) applies the same Hessian convention to both polarizations and [matches a $\beta$ tail](../verification/sec6_12pn_binary_dynamics.py). In particular

$$
\phi_{\rm tide}=\tfrac12 E_{ij}x^ix^j,\qquad
\beta_{\rm tide}=\tfrac12 B^\beta_{ij}x^ix^j,\qquad
a_{\rm tide}=-B^\beta_{ij}x^ix^j .
$$

**Direct curvature test.** On the stationary Minkowski matching background let $h_{00}=-2\phi$, $h_{ij}=-2\phi\delta_{ij}$ and $h_{0i}=A_i$. For *arbitrary* independent harmonic quadratic polynomials $\phi,\beta$ (five independent STF components each), choose $\mathbf A=-\mathbf x\times\nabla a/3$. The code differentiates this potential, verifies $\nabla\times\mathbf A=\nabla a$, and forms

$$
R_{abcd}^{(1)}=\tfrac12(h_{ad,bc}+h_{bc,ad}-h_{ac,bd}-h_{bd,ac}).
$$

All components of the linear Ricci tensor vanish, so Riemann equals Weyl. The direct contractions give

$$
E_{ij}=\phi_{,ij},\qquad
B^W_{ij}=\tfrac12\partial_j(\nabla\times\mathbf A)_i=\tfrac12a_{,ij}=-\beta_{,ij}=-B^\beta_{ij}.
$$

There is **no factor of two** between the magnetic tensors themselves. A reversal of Hodge orientation reverses $B^W$, not the scalar contact: all operators below have exactly two magnetic legs. In particular $E-iB^W$ linearizes to $\mathrm{Hess}(\phi+i\beta)$, consistent with $w\simeq\phi-ia/2$. This stationary identification is for matching **independent local STF sources**; there is no assumption of a global time-independent twist potential for an orbiting companion.

## 2. Companion field and the velocity measured by the recipient

Fix $\mathbf n=(\mathbf z_1-\mathbf z_2)/r$ (source to field point) and $\mathbf v=\mathbf v_2-\mathbf v_1$ (source velocity in body 1’s instantaneous rest frame). These choices imply $\dot r=-\mathbf n\cdot\mathbf v$. Write $q=m_2/r^3$, $\mathbf h=\mathbf n\times\mathbf v$; parentheses carry weight $1/2$. The leading tensors are

$$
E_{ij}=q(\delta_{ij}-3n_i n_j),\qquad
B^W_{ij}=-6q n_{(i}h_{j)},\qquad B^\beta_{ij}=+6q n_{(i}h_{j)}.
$$

Swapping the two bodies reverses both $\mathbf n$ and $\mathbf v$, leaves $\mathbf h$ fixed, reverses the normalized magnetic quadrupole but leaves the scalar unchanged. If one chooses $\mathbf n$ from recipient to source **with the same** $\mathbf v$, the quadrupole formula is unchanged ($n_i h_j$ is even in $\mathbf n$); higher spatial derivatives require a consistent direction choice.

**Independent boost computation.** In an initially inertial chart write $U=m_2/|\mathbf x-\mathbf z_2(t)|$. The linear rest-Schwarzschild perturbation is $2U\,\mathrm{diag}(1,1,1,1)$. Pulling it back by $dt'=dt-\mathbf v_2\cdot d\mathbf x$, $d\mathbf x'=d\mathbf x-\mathbf v_2dt$ gives $h_{00}=2U$, $h_{ij}=2U\delta_{ij}$, $h_{0i}=-4U v_{2i}$, and $\partial_t U=-\mathbf v_2\cdot\nabla U$. The script uses the Taylor jet of the Green function, verified by $U^2 |\mathbf x-\mathbf z_2|^2=m_2^2$, forms the full linear curvature, and verifies vacuum at the field point. It then boosts **all four tensor indices** into the recipient’s rest tetrad, keeping terms through first order in velocities. Both individual velocities cancel in favor of their difference. The time derivatives of $h_{ij}$ enter the raw magnetic components; dropping them before forming the symmetric Weyl tensor is not justified. Choosing the $x$ axis along $\mathbf n$ entails no loss of generality; all three components of both velocities remain symbolic. Acceleration and terms of order $v^2$ in $E$, or $v^3$ in $B$, are not needed at leading contact order.

**Taylor–Poisson comparison, including the sign.** S. Taylor and E. Poisson, [*Nonrotating black hole in a post-Newtonian tidal environment*](https://arxiv.org/abs/0806.3052), [Eqs. (7.9)–(7.11)](</var/tmp/papers/pntidal.tex#L2650-L2687>), use the same $\mathbf n$ but display $\mathbf v_1-\mathbf v_2$ in their magnetic moment. Their electric field is $-3q n_{\langle ij\rangle}$ and their $\mathcal B$ is $-6q n_{(i}[\mathbf n\times(\mathbf v_1-\mathbf v_2)]_{j)}$ in geometric units. Their [Eq. (3.9)](</var/tmp/papers/pntidal.tex#L1063-L1079>) fixes the convention: in the buffer limit $g_{0i}=+(2/3)[\mathbf x\times(\mathcal B\mathbf x)]_i$. Its curl is $-2\mathcal B\mathbf x$ by tracelessness. Thus **$\mathcal B_{\rm TP}=B^\beta=-B^W$**, and both sign and magnitude agree after conversion. In TP units the geometric quadrupoles are $\mathcal E/c^2$, $\mathcal B/c^3$. Their Eqs. (6.33)–(6.35) relate barred local components by a near-identity post-Newtonian triad/time change; Eqs. (7.32)–(7.37) give the circular black-hole-frame specialization. These frame changes do not modify the leading tensors. No higher-rank binary formula is attributed to that paper.

## 3. General orbit: local interaction, then Legendre transform

Use the matched bracket $L_A=(32/42525)m_A^9[49(E:E)(B:B)+8(E:B)^2-114\,\mathrm{tr}(E^2B^2)]$; either $B^W$ or $B^\beta$ can be used here. If $\mathbf n=\hat x$ and $\mathbf v_\perp=v_\perp\hat y$, then $E=q\,\mathrm{diag}(-2,1,1)$, $B^\beta_{xz}=B^\beta_{zx}=3qv_\perp$. The three terms before their Wilson weights are $(108,0,45)q^4v_\perp^2$. Thus the result is positive for nonradial motion, zero for purely radial motion, and the factor multiplying $q^4 v_\perp^2$ is $(32/42525)(49\cdot108-114\cdot45)=64/525$.

Put $K=(64/525)S$, $\mu=M\nu$, and take the separation coordinate in the Newtonian kinetic term. At this accuracy $d\tau_A/dt=1+O(v^2)$, so summing the two worldline insertions gives

$$
L=\tfrac12\mu v^2+\frac{\mu M}{r}+\frac{K}{r^{12}}v_\perp^2,\qquad
\boxed{\delta H=-\frac{K}{\mu^2 r^{12}}[p^2-(\mathbf n\cdot\mathbf p)^2]}.
$$

Here $\mathbf p$ is canonically conjugate to the relative coordinate (one may choose $\mathbf z_2-\mathbf z_1$ so its velocity is $\mathbf v$). The radial momentum is $\mu v_r$ and the transverse momentum is $(\mu+2K/r^{12})\mathbf v_\perp$. Hence the transverse kinetic Hamiltonian is $p_\perp^2/[2(\mu+2K/r^{12})]$: expanding at fixed $p$ gives $-\delta L(r,\mathbf p/\mu)$, not $+\delta L$. At fixed $v$ the Legendre energy correction instead equals $+\delta L$ because the momentum itself changes. At fixed circular angular momentum $J$ the correction to the minimized energy is negative by the envelope theorem: evaluate $-KJ^2/(\mu^2 r^{14})$ on the unperturbed circular orbit. Its radial force at fixed $J$ is inward.

## 4. Circular Kepler law, invariant energy and phase

Keeping only the first order in $K$, let $r_0=(M/\Omega^2)^{1/3}$ and $e_r=K/(\mu r^{12})$. Vary $r$ at fixed $\Omega$ in $L_{\rm circ}=\mu r^2\Omega^2/2+\mu M/r+K\Omega^2/r^{10}$. Then

$$
\Omega^2=\frac{M}{r^3}(1+10 e_r),\qquad
\Omega=\sqrt{M/r^3}(1+5 e_r),\qquad
r(\Omega)=r_0(1+\tfrac{10}{3}e_{r_0}).
$$

This $r$-dependent Kepler correction belongs to the displayed Lagrangian coordinate choice. On that orbit $E=\Omega\partial_\Omega L_{\rm circ}-L_{\rm circ}=-\mu M/(2r)+6KM/r^{13}$. Expanding also the Newtonian piece at the shifted radius gives another $+(5/3)KM/r_0^{13}$. Equivalently, on-shell $\delta L_{\rm circ}(\Omega)=KM/r_0^{13}\propto\Omega^{26/3}$ and applying $\Omega\partial_\Omega-1$ gives $23/3$. Thus

$$
E(x)=-\frac{M\nu x}{2}+\frac{23}{3}\frac{KM}{r_0^{13}}
=-\frac{M\nu x}{2}+\frac{1472}{1575}M\nu^4(1-5\nu+5\nu^2)x^{13}.
$$

Only the Newtonian and designated Love terms are written. Indeed $S_X=X_1^9X_2^4+X_2^9X_1^4=\nu^4(X_1^5+X_2^5)=\nu^4(1-5\nu+5\nu^2)$ since $X_1+X_2=1$. The positive **binding magnitude** $-E$ therefore decreases at fixed $x$, even though $E$ increases. Relative to the Newtonian energy the correction scales as $x^{12}$, as required.

For the dominant quadrupole harmonic use $f=\Omega/\pi$ and the TaylorF2 convention $\Psi(f)=2\pi f t_f-2\phi(t_f)-\pi/4$. Balance gives $\dot E=-F_N$, $F_N=(32/5)\nu^2 x^5>0$, so

$$
\frac{d^2\Psi}{d\Omega^2}=2\frac{dt}{d\Omega}=-2\frac{dE/d\Omega}{F_N}.
$$

A plus sign requires $E$ on the right to denote the **positive** binding magnitude. A sign error is visible already at Newtonian order: the standard TaylorF2 coefficient is $+3/(128\nu)$. Up to the irrelevant integration constants $a+b\Omega$, twice integrating gives

$$
\Psi_N=\frac{3}{128\nu}x^{-5/2},\qquad
\delta\Psi_{F_N}=-\frac{299}{3990}\frac{S_X}{\nu^2}x^{19/2}
 =\Psi_N\!\left[-\frac{19136}{5985}\frac{S_X}{\nu}x^{12}\right].
$$

The curvature of each term is checked separately using $u=\sqrt{x}$ and $d/d\Omega=M(3u^2)^{-1}d/du$. This isolates **only the conservative-energy insertion** into fixed Newtonian flux. An induced radiative multipole and the correction to the orbital multipoles from the changed circular radius can enter a physical flux at the same relative PN order. No cancellation or absence of such terms is assumed; a complete 12PN tidal waveform would need a flux calculation as well.

**Restoring units.** Use $x=(GM\Omega/c^3)^{2/3}$, replace $M$ by $Mc^2$ in the energy, use $F_N=(32c^5/5G)\nu^2x^5$, and replace $K$ by $K_{\rm phys}=(64/525)G^{12}S/c^{24}$ in the Lagrangian, Hamiltonian and $e_r$ when masses are in mass units, $v$ in velocity units and $p$ a physical momentum. The Kepler prefactor then becomes $GM/r^3$. The dimensionless phase is unchanged.

## 5. All five 14PN mixed leading contacts on a circular orbit

Use **unweighted** STF spatial derivatives of the Weyl quadrupoles, not a rescaled octupole or hexadecapole convention. With $d_\ell=(2\ell-1)!!\,m_B/r^{\ell+1}$, the source-to-field $\mathbf n$ and $\mathbf h=\mathbf n\times\mathbf v$ of §2 give

$$
E_L=(-1)^{\ell+1}d_\ell n_{\langle L\rangle},\qquad
B^\beta_L=2(-1)^\ell d_\ell h_{\langle i_1} n_{i_2}\cdots n_{i_\ell\rangle},\qquad B^W_L=-B^\beta_L.
$$

To derive these, differentiate $-m_B/|r\mathbf n+\mathbf x|$ or the local boosted $B_{ij}$ at fixed source velocity and STF the external indices. For example take $r=m_B=1$, $\mathbf n=\hat x$, $\mathbf v=\hat y$, a dummy displacement $s\boldsymbol\xi$ with $\boldsymbol\xi=(X,Y,Z)$, and $G(s)=(1+2sX+s^2|\boldsymbol\xi|^2)^{-1/2}$. The electric rank-$\ell$ polynomial is $-\partial_s^\ell G|_0$. The magnetic quadrupole contracted with two $\xi$ at the displaced point is $6Z(X+s|\boldsymbol\xi|^2)G^5=-2Z\partial_s G^3$. Its STF $(\ell-2)$nd derivative yields the magnetic formula; there is no extra $\ell$-dependent magnetic normalization. The calculation uses Cartesian tensor polynomials $T_L \xi^L$ (a sphere-profile convention $T_L n^L/\ell!$ would require the factorial).

For each species assignment the table gives $L_A/(m_A^{11}m_B^4 v_\perp^2/r^{14})$, i.e. the **leading contact on one recipient**. The second body is obtained by exchange. Each row uses the [minimal Cartesian channel coefficients](<../paper/main.tex#L301-L316>), contracted with the actual companion moments, not a generic nonzero external probe.

| Electric pair $\mid$ magnetic pair | Circular coefficient |
|:---|---:|
| $22\mid24$ | $-512/24255$ |
| $24\mid22$ | $-1024/24255$ |
| $22\mid33$ | $+256/10395$ |
| $33\mid22$ | $+64/1155$ |
| $23\mid23$ | $+256/17325$ |

Thus **none of the five contacts disappears**. In $23\mid23$ the axial electric pair (even $J=2,4$) vanishes for coaxial electric moments, but the $J=1,3,5$ channels survive. The five coefficients total $11456/363825$. This is neither a complete 14PN Hamiltonian nor a statement about the sum of *all* 14PN effects; PN descendants of lower-order interactions, among other terms, are not included.

## 6. Which geometries are positive, negative, or null?

The following sign statements concern the **local Lagrangian** on real STF fields. A sign of its direct Hamiltonian insertion at the same unperturbed canonical data is the opposite sign. It is not in general the sign of a circular energy at fixed frequency; §4 supplies that additional dynamics.

**Two quadrupoles.** With $V_a=\epsilon_{abc}E_{bd}B_{cd}$ and $M_{abc}=\mathrm{STF}_{abc}(\epsilon_{ija}E_{bi}B_{cj})$, the exact sign for arbitrary real $E,B$ is

$$
\mathrm{sgn}\,L_{22|22}=\mathrm{sgn}(30\|M\|^2-7\|V\|^2),
$$

since $L/m_A^9=128\|M\|^2/2835-64\|V\|^2/6075$. Thus the squared spin-3 norm must exceed $7/30$ times the squared spin-1 norm for a positive interaction; equality is null even when the channels are active. $V$ is the axial vector of the commutator: if $E,B$ commute the interaction is nonnegative, but commuting does **not** imply zero. For $E=\mathrm{diag}(1,-1,0)$ and $B=\mathrm{diag}(1,1,-2)$ the result is $+256/945$ in units $m_A^9$; replacing $B$ by $B_{12}=B_{21}=1$ with other entries zero instead gives $-1024/42525$. Proportional $B=E$ is null. A null example with active spins is $B=2\,\mathrm{diag}(1,1,-2)+3\sqrt5(\hat x\hat y+\hat y\hat x)$ with this same triaxial $E$: the cross term vanishes by a coordinate reflection and the two values cancel.

The ordinary binary is **not** in the negative cone just because $B$ is off-diagonal. For axisymmetric $E=q\,\mathrm{diag}(-2,1,1)$ the entire invariant bracket (without $32m_A^9/42525$) is

$$
q^2[18(B_{12}^2+B_{13}^2)+90(B_{22}-B_{33})^2+360 B_{23}^2].
$$

Its null space for $q\ne0$ is precisely $B\propto E$. The circular quadrupole has only $B_{13}=B_{31}\ne0$ in this frame: $\|V\|^2=81 q^4v_\perp^2$, $\|M\|^2=(108/5)q^4v_\perp^2$, with ratio $4/15>7/30$. This explains the positive sign without relying on cancellation of large invariant terms.

**Quadrupole and magnetic octupole.** Put $S_j=\|[E_2 B_3]_j\|^2$ in the same Cartesian STF normalization. Then $L/m_A^{11}=1472S_4/2338875-128S_2/654885$, with sign determined by $161 S_4-50 S_2$. In particular: either spin alone need not describe the sign, both absent gives zero, and $S_4/S_2=50/161$ is the active null cone for $S_2>0$.

For explicit examples use *tensor* polynomials, with $\rho^2=X^2+Y^2+Z^2$, $e=Z^2-\rho^2/3$, $t=2XZ$, $b=X(Z^2-\rho^2/5)$, $a=Z^3-3Z\rho^2/5$. These axes simply rotate the orbital triad used earlier.

| $(E_2,B_3)$ | $S_2$ | $S_4$ | $L/m_A^{11}$ |
|:---|---:|---:|---:|
| $(e,b)$, circular shape stripped of scale | $8/225$ | $1/63$ | $+64/21049875$ |
| $(t,b)$ | $2/25$ | $1/126$ | $-32/3007125$ |
| $(e,a)$, common axis | $0$ | $0$ | $0$ |
| $(t,\sqrt{14}a+6b)$ | $184/25$ | $16/7$ | $0$ |

The last line is cancellation of active channels, not a vanishing tide. For an axisymmetric nonzero $E_2$, a rotation about its axis separates the magnetic $m$ subspaces. The displayed $m=1$ representative has positive coefficient; the $m=2,3$ representatives $(X^2-Y^2)Z$ and $X^3-3XY^2$ give $+256/7016625$ and $+1472/2338875$ at $E_2=e$. Invariance under these rotations rules out cross terms between distinct $|m|$ and fixes the same sign on the two real components of each nonzero $|m|$. Only the axisymmetric $m=0$ octupole is null in that slice; triaxial $E_2$ permits the negative and active-null geometries above.

## 7. Position relative to exact geometry and linear Chandrasekhar duality

**One-sided type D is the geometric precedent, not a new equivalence claimed here.** Paul Tod, [*One-sided type-D Ricci-flat metrics*, arXiv:2003.03234v2](https://arxiv.org/abs/2003.03234v2) ([primary PDF](</var/tmp/papers/2003.03234.pdf>)), studies *real Riemannian* Ricci-flat four-metrics with one nonzero type-D chiral Weyl half; the other need not be type D. Section 2, Eqs. (1)–(3), constructs the Killing spinor/vector; Eqs. (12), (15)–(19) give a local metric with $u_{XX}+u_{YY}+(e^u)_{ZZ}=0$ and $W=c_1^{-1} Z(1-Zu_Z/2)$. This is the Boyer–Finley or $SU(\infty)$ dispersionless Toda equation. Tod recovers the expressions of M. Przanowski and S. Białecki, [*Lie-Bäcklund Transformation and Gravitational Instantons*, Acta Phys. Pol. B **18**, 879–889 (1987)](https://www.actaphys.uj.edu.pl/fulltext?series=Reg&vol=18&page=879) ([original PDF](</var/tmp/papers/przanowski-bialecki-1987.pdf>)). Their §3, Eqs. (25)–(26), (43)–(49), relates the one-sided type-D potential equation to the same Toda master equation as the rotational self-dual vacuum problem via a Lie–Bäcklund transformation; the reconstructed metric classes are not identical. Tod’s §4.1 also discusses a *different* Przanowski result for (anti-)self-dual Einstein metrics of nonzero scalar curvature. Do not equate any of these statements with generic Lorentzian type D or full self-duality of the Schwarzschild tidal metric.

With a **second commuting Killing vector**, Tod §§3–4, Eqs. (28)–(32), uses Ward’s transformation to reduce the $Y$-independent Toda equation to an axisymmetric flat Laplace equation in auxiliary coordinates. No second isometry is assumed for generic non-axisymmetric tidal data. Our [complex stationary Schwarzschild branch](<../paper/main.tex#L107-L142>) has a fixed type-D chiral block. Its spherical equation $F_{ZZ}+\Delta_{S^2}\log F=2$ is locally the same Toda PDE: in sphere isothermal coordinates $g_{S^2}=e^\sigma(dX^2+dY^2)$, one has $\Delta_0\sigma=-2e^\sigma$; set $u=\log F+\sigma$ and $Z$ equal to the dimensionless radial coordinate. The sphere curvature supplies precisely the constant 2. Establishing a Schwarzschild-horizon and tidal-matching statement requires additional boundary data; it does not follow from Toda equivalence or from Tod’s two-isometry linearization.

**Linear rotation versus a nonlinear Love-vertex selection rule.** Roman Berens, Lam Hui, Daniel McLoughlin, Riccardo Penco and John Staunton, [*Geometric Symmetries for the Vanishing of the Black Hole Tidal Love Numbers*, arXiv:2510.18952v2](https://arxiv.org/abs/2510.18952v2) ([primary PDF](https://arxiv.org/abs/2510.18952)), treat *static linear perturbations* of Schwarzschild. In the spin-2 quadratic action, Eqs. (4.27)–(4.31), an additional off-shell $SO(2)$ mixes the even field $\delta\varphi$ and the odd scalar $\chi$; Appendix E, Eqs. (E.6)–(E.9), shows invariance up to a total derivative. It is an ordinary constant rotation on $(\delta\varphi,\sqrt{\Omega_w}\,\chi)$ with radial weight $\Omega_w=r^4/\Delta^2$ (not orbital frequency). In the unnormalized doublet the off-diagonal entries are $-\Omega_w^{1/2}\sin\alpha$, $+\Omega_w^{-1/2}\sin\alpha$. Use Eq. (E.6): Eq. (4.31) prints a positive exponent in *both* entries, inconsistent with the infinitesimal Eq. (E.7). The separate $SO(3,1)$ harmonic ladders change $\ell$, not the power of the tide. This work identifies an antecedent for a rotation of linear master fields, **not** an all-multipole nonlinear response theorem. The [stationary Schwarzschild EFT corollary](<../paper/main.tex#L200-L212>) instead restricts the degree-four Love vertex to chiral bidegree $(2,2)$, giving an exact $SO(2)$ of that vertex. It need not be an off-shell symmetry of unrestricted nonlinear gravity or of every higher-degree Love action; neither prior source fixes the 12PN Wilson coefficient.

## Reproduce

The [standalone exact verification script](../verification/sec6_12pn_binary_dynamics.py) uses SymRS with rational coefficients and no numerical fitting. It checks all Ricci, electric and magnetic components of each test metric, the arbitrary relative-velocity contraction, Legendre transform, circular elimination, mass identity, both phase curvatures, all five higher-rank contacts, and cone witnesses.

```sh
python -B verification/sec6_12pn_binary_dynamics.py
```

Expected final line: `ALL CHECKS PASS`.
