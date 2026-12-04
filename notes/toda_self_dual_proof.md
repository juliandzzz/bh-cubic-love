# Self-dual stationary Schwarzschild tides and the Toda obstruction

## Statement and conventions

Let \(\Omega\) be the unit round metric, \(\Delta=D^A D_A\) (so \(\Delta Y_{\ell m}=-\ell(\ell+1)Y_{\ell m}\)), and \(x=r_{\rm areal}/M-1\) on the unperturbed exterior, with \(G=c=1\). We work in complexified stationary vacuum general relativity: the two Ernst disk coordinates \(w,t\) (where \(t=\widetilde w\), not the time coordinate) are independent. Schwarzschild has \(w=t=-1/x\). The following result concerns a **formal** expansion in tidal amplitudes, for arbitrary finite multipole data, hence every coefficient of arbitrary multipole labels. It does not assert convergence in the amplitude on the unbounded exterior.

For linear data \(K_1=\sum_{\ell\geq1,m}c_{\ell m}P_\ell'(x)Y_{\ell m}\), there is a formal solution of

\[
  w=-1/x,\qquad \gamma/M^2=dx^2+F\Omega,\qquad
  F=(x^2-1)(1+K),\qquad t=2F/F_x-x,\qquad
  F_{xx}+\Delta\log F=2
\]

with each coefficient of \(K\) polynomial in \(x\). Fixing the homogeneous polynomial at each higher order makes this solution unique within the polynomial class. In particular every resonant Toda integral vanishes. For real data the proof takes a limit of smooth finite-dimensional Gram solutions; complex data follow by polynomial continuation, not by treating a general complex perturbation as Hermitian. The electric-normalized chiral Weyl matrix \(E-iB\) has the Schwarzschild eigenvalues on this solution; no claim about the other Weyl chirality is needed.

The conclusion about Love numbers concerns **homogeneous finite-size responses after subtraction of forced terms**, not individual inverse powers in a nonlinear Ernst field. Section 6 makes the matching convention and its scope explicit.

## 1. Exact stationary reduction and horizon

Suppress the constant factor \(M^2\) in the three-metric and write \(q=F_x/(2F)\). The disk action has kinetic term \(2\partial w\cdot\partial t/(1-wt)^2\). Its vacuum equations are

\[
 R_{ij}[\gamma]=\frac{w_i t_j+t_i w_j}{(1-wt)^2},\qquad
 \nabla^2 w+\frac{2t}{1-wt}|dw|^2=0,\qquad
 \nabla^2 t+\frac{2w}{1-wt}|dt|^2=0.
\]

Norm squares here are complex bilinear. For the metric \(dx^2+F\Omega\), the second fundamental form of the angular leaves is \(q F\Omega\). The Gaussian-normal curvature identities (or the Christoffel formula) and two-dimensional conformal curvature give

\[
 R_{xx}=-2(q_x+q^2),\quad R_{xA}=-D_Aq,\quad
 R_{AB}=\tfrac12(2-F_{xx}-\Delta\log F)\Omega_{AB}.
\]

The right side of the Einstein equation has exactly the displayed \(xx,xA\) components and zero angular components for \(w=-1/x\), \(t=q^{-1}-x\), since \(1-wt=1/(xq)\). Also \(\nabla^2 f=f_{xx}+2q f_x+F^{-1}\Delta f\). In the \(w\) equation the radial terms are \(-2/x^3+2q/x^2+2t/[(1+t/x)x^4]=0\). In the \(t\) equation substitute \(t_x=-q_x/q^2-1\); the radial part equals \(-q_{xx}/q^2-6q_x/q-4q=-F_{xxx}/(2Fq^2)\), the angular part is \(-\Delta q/(Fq^2)\), and their sum is \(\partial_x(2-F_{xx}-\Delta\log F)/(2Fq^2)\). This proves the equivalence in the ansatz on the exterior, order by order; \(\Delta\log F=\Delta\log(1+K)\) avoids any branch issue on the auxiliary interval.

For the lift let \(V=e^{2\phi}=(1-wt)/[(1-w)(1-t)]\), \(u=V-ia=(1+w)/(1-w)\), and let \(s\) be the time coordinate. With \(g=-V(ds-A)^2+V^{-1}\gamma\) and \(dA=V^{-2}*_\gamma da\), in units \(M=1\) we have

\[
 V^{-1}=(x+1)^2 q-(x+1),\qquad a=i(u-V),\qquad u=\frac{x-1}{x+1}.
\]

Near the physical horizon \(x=1\), for \(F=(x^2-1)(1+K)\) with smooth coefficients, \(V^{-1}=(x+1)/(x-1)+O(1)\) and \(a=O((x-1)^2)\). The twist two-form is smooth there, including its mixed components, and its sphere pullback is

\[
  i\big[(x+1)^2 F_{xx}/2-(x+1)F_x+F\big]\operatorname{vol}_{\Omega}.
\]

For general \(M\) the form has the additional constant factor \(M\). The angular mean of \(F\) is \(x^2-1\): it has second derivative 2 and is zero at both endpoints. Hence the period of the twist form is zero, so a smooth global potential on a product neighborhood of the horizon exists, with radial component gauged to zero. The change \(ds=dv-M(x+1)dx/(x-1)\) cancels the leading radial pole in the lifted metric, while \(F/V\) tends to a smooth nondegenerate angular metric. This is the future-horizon regular branch. The condition \(F(-1)=0\) is used only for the auxiliary polynomial problem; it is not a second physical horizon condition. The mean fixes the background monopole in this ansatz, and the zero twist period excludes a NUT monopole.

## 2. Finite Gram solutions

Use a stereographic coordinate \(z=s_1+is_2\) distinct from the disk fields. The unit sphere metric is \(4|dz|^2/(1+|z|^2)^2\). With \(\partial_z=(\partial_{s_1}-i\partial_{s_2})/2\),

\[
  \Delta=(1+|z|^2)^2\partial_z\partial_{\bar z},\qquad
  \Delta\log(1+|z|^2)=1.
\]

The factor 4 in \(\Delta_{\mathbb R^2}=4\partial_z\partial_{\bar z}\) cancels the 4 in the sphere conformal metric. For \(N\geq2\) set \(v_r=\sqrt{\binom{N-1}{r}}z^r\), \(0\leq r<N\). For a positive Hermitian form \(H\), put \(U_j=v\wedge v'\wedge\cdots\wedge v^{(j-1)}\), \(\tau_j=\|U_j\|_H^2\), \(\tau_0=1\). All the jets up to length \(N\) are independent since their full determinant is a nonzero constant triangular determinant in monomial components. Let \(a_j=\tau_{j-1}\tau_{j+1}/\tau_j^2\) for \(1\leq j<N\), with \(a_0=a_N=0\).

For a holomorphic exterior-power vector, \(\partial_z\partial_{\bar z}\log\|U\|^2=\|U'_\perp\|^2/\|U\|^2\), by differentiating the Hermitian norm. In \(U'_j\), only the term replacing \(v^{(j-1)}\) by \(v^{(j)}\) survives. Wedge decomposition along the first \(j\) jets shows \(\|(U'_j)_\perp\|^2=\tau_{j-1}\tau_{j+1}/\tau_j\): the orthogonal component of the new jet has squared norm \(\tau_{j+1}/\tau_j\). Thus \(\partial_z\partial_{\bar z}\log\tau_j=a_j\), also for \(j=N\) by the constant determinant. With \(\delta^2b_j=b_{j-1}-2b_j+b_{j+1}\) and \(f_j=(1+|z|^2)^2 a_j\),

\[
  \Delta\log f_j=\delta^2 f_j+2,\qquad f_0=f_N=0.
\]

For the other chart \(\zeta=1/z\), reverse the vector components using the constant permutation matrix \(J\), so \(v(z)=z^{N-1}Jv(\zeta)\). Triangularity of the derivative transformation gives \(U_j(z)=(-1)^{j(j-1)/2}z^{j(N-j)}(\wedge^j J)U_j(\zeta)\). Hence \(a_j(z;H)=|z|^{-4}a_j(\zeta;J^*HJ)\), and \(f_j\) is smooth and positive at infinity. At \(H=I\), \(\tau_1=(1+|z|^2)^{N-1}\), \(f_1=N-1\); the discrete equation recursively gives \(f_j=q_j=j(N-j)\). This \(q_j\) is a lattice weight, distinct from \(q=F_x/(2F)\) above.

Put \(h=2/N\), \(x_j=-1+jh\), and \(K_j=f_j/q_j-1\) at the interior nodes. Since \(q_j=(1-x_j^2)/h^2\), the exact equation becomes

\[
  \delta_h^2[(1-x^2)K]-\Delta\log(1+K)=0,\qquad
  ((1-x^2)K)_0=((1-x^2)K)_N=0,
\]

where \(\delta_h^2=h^{-2}\delta^2\). Endpoint values of \(K\) itself are neither discretely prescribed nor divided by \(q_j\).

## 3. Surjectivity onto the discrete linear modes

Evaluation at the \(N-1\) interior nodes identifies their values with polynomials of degree at most \(N-2\). On such polynomials \(A_h p=\delta_h^2[(1-x^2)p]\) agrees with the grid operator: the polynomial at the neighboring endpoints is multiplied by zero. The degree of \(A_h p\) is at most \(\deg p\), its coefficients are polynomials in \(h^2\) by the centered Taylor formula, and its diagonal entry in degree \(d\) is \(-(d+1)(d+2)\). Thus the eigenpolynomials \(p_{d,h}\), normalized monic, are unique; their coefficients are polynomial in \(h^2\) since triangular elimination divides only by nonzero constant eigenvalue differences. At \(h=0\) these are monic multiples of \(P'_{d+1}\), by differentiating the Legendre equation. The constant eigenpolynomial \(d=0\) is included. The real kernel of \(A_h-\Delta\) has dimension \(\sum_{\ell=1}^{N-1}(2\ell+1)=N^2-1\).

The differential of the Gram map lies in this kernel by the exact equation. If the differential annihilates a Hermitian direction \(A\), then in particular \(\delta f_1=0\), so \(\Delta[(v^*Av)/(v^*v)]=0\). The ratio is a smooth function of the sphere, hence constant, say \(c\). The monomials \(\bar z^r z^s\) are linearly independent as polynomials in two real coordinates, so \(A=cI\). On traceless Hermitian matrices the differential is therefore an isomorphism onto the real kernel. At fixed \(N\), the Gram map near \(I\) is smooth and real analytic in the matrix entries. At order \(r\) in \(H=I+\sum_{r\geq1}\epsilon^r A_r\), changing \(A_r\) changes the coefficient of \(K\) only by this differential. Thus one may choose the first coefficient freely in the real kernel and set every higher-order kernel component to zero. For any finite number of orders this is realized by a polynomial matrix curve positive for sufficiently small real \(\epsilon\); no uniform neighborhood in \(N\) or in perturbative order is assumed.

## 4. Coefficientwise continuum limit and obstruction

Fix a maximal input degree \(L\geq1\) and a target order \(n\). Express the initial data in the monic radial normalization, use the same angular coefficients on the grid, and take \(N>nL\). Put \(Q_r=[\log(1+K)-K]_{\epsilon^r}\), which is a polynomial in lower coefficients. Inductively at each \(r\leq n\), \(Q_r\) has angular degree at most \(rL\) (harmonic products) and radial degree at most \(r(L-1)\) (polynomial products). The latter is at most \(N-2\), so polynomial evaluation loses no radial information. The equation in the sampled basis \(p_{d,h}Y_{\ell m}\) is

\[
 (\ell(\ell+1)-(d+1)(d+2))\,K_{r;d,\ell m}
      =-\ell(\ell+1) Q_{r;d,\ell m}.
\]

Since an exact Gram solution with the chosen lower coefficients and zero higher kernel coefficients exists at each such \(N\), every resonant right side is zero on this grid. Every nonresonant coefficient is fixed by division by the displayed nonzero **constant**; any coefficient outside the stated bounds is zero, including high kernel coefficients by normalization. The angular monopole at nonlinear orders is zero since \(A_h\) is invertible there and the right side is zero. This supplies the induction and also shows that, treating \(h^2\) as an indeterminate, the canonical coefficients are polynomials in \(h^2\): the changes of monic radial basis are unit triangular and all divisions are by constants. The resonances are polynomial identities, since they vanish at infinitely many \(h^2=4/N^2\). At \(h=0\) the difference quotient becomes the continuum second derivative, and these identities prove the continuum equation at every order. The convergence asserted is coefficientwise at fixed order and hence uniform on compact radial sets (also with all fixed-order derivatives). No passage of an infinite-order sum through the limit is used.

At \(\ell\geq1\), set \(U=(x^2-1)K_{r;\ell m}\) and \(V_\ell=(x^2-1)P'_\ell\). Multiply the continuum mode equation \(U''-\ell(\ell+1)K_{r;\ell m}=\ell(\ell+1)Q_{r;\ell m}\) by \(V_\ell\) and use \(V_\ell''-\ell(\ell+1)P'_\ell=0\). The integral of the left side is \([V_\ell U'-V'_\ell U]_{-1}^1=0\), since both polynomial numerators vanish at both endpoints with finite derivatives. This yields exactly

\[
  I_\ell^{\rm SD}(r)=\int_{-1}^1 (x^2-1)P'_\ell(x)Q_{r;\ell m}(x)\,dx=0.
\]

No orthogonality claim at \(\ell=0\) is needed; its separately fixed polynomial solution is zero at nonlinear order. All constructions through finite order are polynomial in the real tidal amplitudes, so the identities extend to their complexification. Arbitrary finitely supported real angular data and all individual polarized multipole coefficients are thereby included. In particular \(\ell=1\) is a legitimate Toda mode, even though its linear value does not represent a rank-one radiative Weyl tidal tensor.

The homogeneous decaying radial solution is proportional to \(U_{\rm d}=V_\ell(x)\int_x^\infty V_\ell(s)^{-2}ds\) in the variable \(U\). The formula is regular on \(x>1\) because the roots of \(P_\ell'\) lie in \((-1,1)\) by interlacing. Since \(V_\ell\sim c x^{\ell+1}\) at infinity, this yields \(K_{\rm d}\propto x^{-\ell-2}\). Since \(V_\ell\) has a simple zero at \(x=1\), \(U_{\rm d}\) tends to a nonzero constant there and \(K_{\rm d}\) has a pole. Thus the polynomial particular solution is the horizon-regular solution once the growing homogeneous coefficient is fixed; a decaying homogeneous admixture is not available.

## 5. Fixed chirality of the four-dimensional Weyl tensor

Choose signature \((-+++)\), orthonormal coframe \(\theta^0=\sqrt V(ds-A)\), \(\theta^i=V^{-1/2}e^i\) with \(e^i\) a \(\gamma\)-orthonormal coframe, orientation \(\epsilon_{0123}=+1\), and curvature \(\mathcal R=d\omega+\omega\wedge\omega\). Define \(E_{ij}=C_{i0j0}\), \(B_{ij}=(*C)_{i0j0}\). In the spatial frame set \(p_i=V_i/(2\sqrt V)\), \(b_i=a_i/(2\sqrt V)\), using \(\gamma\)-frame derivatives. Cartan's first equation yields

\[
 \omega^0{}_i=\omega^i{}_0=p_i\theta^0-\epsilon_{ijk}b_k\theta^j,
 \qquad \omega^i{}_j=\bar\omega^i{}_j-p_j\theta^i+p_i\theta^j-\epsilon_{ijk}b_k\theta^0,
\]

where \(\bar\omega\) is the connection of \(\gamma\). At a normal spatial frame, spatial derivatives of \(p_i,b_i\) along \(\theta^j\) are \(V_{ij}/2-p_i p_j\) and \(a_{ij}/2-b_i p_j\), respectively, with covariant Hessians on \(\gamma\). Evaluating \(\mathcal R^0{}_i\) gives \(E_{ij}=-\mathcal R^0{}_i(0,j)\) and \(B_{ij}=-\epsilon_{ikl}\mathcal R^0{}_j(k,l)/2\), using vacuum \(C=\mathrm{Riem}\). With \(\nabla^2_\gamma a=2\nabla V\cdot\nabla a/V\), this is

\[
 E_{ij}=\tfrac12 V_{ij}+p_i p_j-b_i b_j+(b^2-p^2)\delta_{ij},\qquad
 B_{ij}=\tfrac12 a_{ij}+p_i b_j+b_i p_j-2(p\cdot b)\delta_{ij}.
\]

Consequently, as tensors expressed on the identified spatial frames,

\[
 E-iB=\tfrac12\operatorname{Hess}_\gamma u
       +\frac{du\otimes du-|du|_\gamma^2\gamma}{4V}.
\]

This matrix is diagonal for the exact ansatz: its radial entry is \(u_{xx}/(2M^2)=-2/[M^2(x+1)^3]\); the two angular entries are each

\[
 \frac{1}{M^2}\Big(\frac{F_xu_x}{4F}-\frac{u_x^2}{4V}\Big)
 =\frac{1}{M^2(x+1)^3}.
\]

The eigenvalues are nonzero and the matrix is explicitly diagonal, hence this chirality is type D, not type II. For the precise relation to the Hodge decomposition, \(A_i=\theta^0\wedge\theta^i\), \(S_i=\epsilon_{ijk}\theta^j\wedge\theta^k/2\) satisfy \(*A_i=-S_i\), \(*S_i=A_i\). The block on \(A_i+iS_i\) has Hodge eigenvalue \(+i\); the literal two-form endomorphism \(X_{ab}\mapsto C_{ab}{}^{cd}X_{cd}/2\) on it is \(-(E-iB)\). The eigenvalues quoted above use the electric rather than this two-form sign convention. Reversing orientation swaps the chirality label.

## 6. Matching to the conservative stationary worldline EFT

### Linear source and homogeneous response

In the matching region use \(R=Mx\), which is the areal radius minus \(M\) in the background. At linear order around flat space a vacuum three-metric perturbation has zero three-dimensional linearized Ricci tensor and is pure gauge locally. The growing and decaying Ernst amplitudes therefore enter the flat-space curvature as \(E-iB=\partial_i\partial_j w\) and \(E+iB=\partial_i\partial_j t\) (STF). If \(t=g_L X^{\langle L\rangle}/\ell!\), the rank-\(\ell\) STF derivative tidal moment \((E+iB)_L\) is \(g_L\). A decaying scalar moment is proportional to \(\partial_L(1/R)=(-1)^\ell(2\ell-1)!!n_{\langle L\rangle}/R^{\ell+1}\); its Weyl tensor falls as \(R^{-\ell-3}\), versus \(R^{\ell-2}\) for an applied rank-\(\ell\) tide. Here \(X^i=Rn^i\) are flat Cartesian coordinates. Thus both maps from Ernst amplitude to the corresponding tidal/multipole tensor are nondegenerate for \(\ell\ge2\).

The linearized reconstruction at fixed \(w\) is \(\delta t=-(x^2-1)^2\partial_x\delta K/(2x^2)\). The independent radial behaviors of \(\delta K\) at infinity are \(x^{\ell-1}\) and \(x^{-\ell-2}\); they map to \(x^\ell\) and \(x^{-\ell-1}\) with nonzero leading factors \(-(\ell-1)/2\) and \((\ell+2)/2\), respectively, for \(\ell\ge2\). For the monic \(T_\ell\) used in the perturbation solver, \((x^2-1)K_1'=-4T_\ell\) gives \(\delta t=2(1-x^{-2})T_\ell\). The \(\ell=1\) polynomial has zero derivative and does not apply an STF Weyl tide. The monopole and dipole response conventions fix the mass, NUT charge, center and spin rather than matching independent Love numbers.

### Forced inverse powers are not Love coefficients

The exact nonlinear reconstruction is

\[
 t=-\frac1x-\frac{(x^2-1)^2}{2x^2}\,
 \frac{\partial_x K}{1+K+(x^2-1)\partial_x K/(2x)}.
\]

It need not be polynomial even at fixed tidal order. For example, take \(K_1=xP_2(\cos\theta)\). The \(\ell=2\) part of \(P_2^2\) is \((2/7)P_2\); the corresponding \(K_2\) is \((2/7)(-x^2/2+1/4)P_2\). The raw \(\epsilon^2 x^{-3}P_2\) coefficient in \(t\) is then \(-1/14\), although the independent decaying branch of \(K_2\) is absent. This is a fixed quadratic reconstruction term and not a local tidal susceptibility.

For odd response order no such raw tail appears in this gauge. At a polarized monomial with input ranks \(\ell_1,\dots,\ell_n\), the Toda polynomial has radial parity \((-1)^{\sum_i\ell_i-n}\), preserved by the even-centered radial inversion; the nonlinear reconstruction of \(t\) flips that radial parity. The angular product selection rule is \(\ell+\sum_i\ell_i\) even, so \(x^{-\ell-1}\) has the opposite radial parity from the order-\(n\) term of \(t\) when \(n\) is odd. This explains why the quadratic counterexample does not contaminate the cubic raw tail in these variables.

One precise four-dimensional subtraction is to invert the post-Minkowskian equations with no localized multipole in the bulk/point-mass particular solution, in the reduced master variable \(\Phi=RK\). Indeed the exact exterior equation is

\[
 \Delta_{\mathbb R^3}\Phi=\frac{M^2\partial_R^2 K-\Delta Q}{R},\qquad Q=\log(1+K)-K.
\]

At fixed order in the tides, every input rank \(\ell_i\) contributes a factor \(M^{\ell_i}\) when the physical growing amplitude is held fixed. The polarized radial degree bound is \(d\leq\sum_i(\ell_i-1)\): in the proof of Section 4, track each monomial in the input amplitudes, noting that products add degree and triangular inversion never raises it. Thus each term \(x^d\) carries a positive mass power \(M^{\sum_i\ell_i-d}\) times \(R^d\).

At each such order the right-hand side above is locally integrable: \(K_{RR}\) annihilates the constant and linear terms, and the remaining singularity is at most \(R^{-1}\). Since \(\Phi=O(R)\) and \(\partial_R\Phi=O(1)\), the boundary terms in its distributional Laplacian on a sphere of radius \(\eta\) tend to zero as \(\eta\to0\); in particular no derivative of a delta distribution is present. Inverting term by term agrees with polynomial inversion, up to prescribed growing data, because the alternative decaying flat solution is \(R^{-\ell-1}Y_{\ell m}\) in \(\Phi\), whose canonical harmonic extension has a rank-\(\ell\) delta derivative as its Laplacian. This provides a subtraction in which the universal nonlinear terms in \(t\) are reconstructed from the same \(K\) particular solution before counting the homogeneous response. The fixed \(w\) sector has no tidal homogeneous response at all in the same exterior gauge.

This is a no-contact matching prescription in four dimensions, order by order in the mass and the tidal data. Exterior polynomiality alone does not compute a finite contact term in an independently stipulated regulator or field basis. In a diagrammatic scheme one must subtract the universal bulk and minimal-worldline terms in the same variables (and lower-order iterations, if present) or establish equivalence to the no-contact prescription. In particular, even if a coefficient of a radial power happens to have the response exponent, it is not by itself a Wilson coefficient. The matching discussion of arXiv:2510.20694 makes the same distinction between minimal-worldline contributions and the local response, and its linear identification of the Ernst variables with Weyl moments has the signs used above.

### Which local tidal operators are probed?

Let \(W_L\) denote the independent stationary STF moments of \(E+iB\), and \(\bar W_L\) those of \(E-iB\). The plus-chirality family has arbitrary applied \(W_L\) and zero applied \(\bar W_L\). The flat stationary quadratic action is cross-diagonal, proportional to \(\nabla w\cdot\nabla t\). Variation of a local worldline tidal action with respect to the \(t\) tidal jet therefore produces the \(w\) response, and variation with respect to the \(w\) tidal jet produces the \(t\) response. Equivalently, for the four-dimensional local matching prescription just given,

\[
   w_{\rm Love}\ \longleftrightarrow \left.\frac{\partial L_{\rm tidal}}{\partial W_L}\right|_{\bar W=0},
   \qquad t_{\rm Love}\ \longleftrightarrow \left.\frac{\partial L_{\rm tidal}}{\partial\bar W_L}\right|_{\bar W=0}.
\]

The proportionality for each \(L\) is nonzero by the flat-space multipole Green function. One uses independent STF jets, quotients by field redefinitions and operators vanishing in the stationary sector, and matches at the first response order of the local vertex (equivalently, subtracts iterated contributions before matching). The local homogeneous action at response order \(n\) has degree \(d=n+1\). Writing \(L_{p,q}\) for its bidegree, the first derivative tests only \(L_{d,0}\), and its vanishing for arbitrary applied \(W\) implies \(L_{d,0}=0\) by Euler homogeneity. The second derivative tests only \(L_{d-1,1}\); its vanishing implies \(L_{d-1,1}=0\) because that component is linear in \(\bar W\). These are identities of polynomials in all jets, hence hold for each independent contraction and set of multipole labels. Reality (or the conjugate branch) gives the two opposite-chirality vanishings. If degree is used to label vertices, the eliminated terms are \(W^d\) and \(W^{d-1}\bar W\), not \(W^n\) and \(W^{n-1}\bar W\) with the response-order convention.

Under electric–magnetic duality \(W\mapsto e^{i\alpha}W\) and \(\bar W\mapsto e^{-i\alpha}\bar W\), bidegree \((p,q)\) has charge \(p-q\).

- **Cubic response, degree 4:** the only surviving bidegree is \((2,2)\). The entire conservative stationary cubic tidal action is invariant under the continuous \(SO(2)\) rotation in this matching, independently of multipole labels or values of the balanced coefficients. This is not a claim that the full Schwarzschild background or point-mass EFT has that symmetry at fixed mass.
- **Quartic response, degree 5:** the permitted pair is \((3,2)\) and \((2,3)\), of charges \(+1,-1\). The real sum does not have continuous \(SO(2)\) invariance unless the charged coefficients vanish for an additional reason. This selection rule does not predict that they are nonzero.
- **Quintic response, degree 6:** the permitted bidegrees are \((4,2),(3,3),(2,4)\), with charges \(2,0,-2\).

Physical time reversal sends \(B_L\mapsto-B_L\) and \(E_L\mapsto E_L\) for these stationary moments, hence interchanges \(W\) and \(\bar W\). A real, exchange-even combination of the charged pair is time-reversal even; a real exchange-odd combination such as \(i(P-\bar P)\), in a real contraction basis, is not. Spatial parity sends \(W_L\mapsto(-1)^\ell\bar W_L\) for Cartesian STF components. For the exchange-even combination parity additionally requires even \(\sum_i\ell_i\); this is automatic for contractions using only metrics and still must be checked if an orientation tensor is used. Physical time reversal is not the axion translation sometimes denoted \(T\) in stationary reduction: a constant shift of the twist potential leaves \(da\) and the metric curvature unchanged. Neither parity nor time reversal forces the allowed charge-one degree-five pair to be absent.
