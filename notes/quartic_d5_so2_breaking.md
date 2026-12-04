# Degree-five stationary Schwarzschild response: matching audit

## What is being tested

Let four incoming Ernst amplitudes have ranks $l_1,\ldots,l_4$ and let $l$ be the output. A nonzero local quintic tidal counterterm, including a nonzero beta function, would break the continuous electric–magnetic rotation: no degree-five polynomial in $W=E+iB$ and $\bar W$ has charge zero. The Toda argument eliminates $(5,0),(4,1)$ and conjugates but does not require the remaining $(3,2)+(2,3)$ coefficient to be nonzero. A coordinate tail in a particular vacuum field is not by itself a local Wilson coefficient.

## Spurion and power counting

In the stationary Ernst coordinates the reflection $(\phi,\beta)\mapsto(-\phi,-\beta)$ leaves $\gamma$ unchanged, and reverses the sign of the background mass and of each linear tide. At fixed buffer radius $R=Mx$, for a scalar response of the analytic minimal theory one must have $n+j$ odd in a term proportional to $\mathcal E^n M^j$. A spatial-metric term in fixed $R$ coordinates instead requires $n+j$ even. The candidate decaying scalar has $j=\sum_{i=1}^4 l_i+l+1$ odd for the parity/time-reversal even configurations considered here. With $n=4$ the scalar power and the scalar response logarithm are **allowed**. It is the metric component at that same mass and radial power, not the scalar, that is forbidden in the analytic minimal sector. Index conversion between $R$ and $x$, and the radial derivative in reconstructing $K$, must not be omitted. For example $K'=-4\phi/(x^2-1)$ for a homogeneous scalar, so $D_l$ induces a $K$ starting one inverse power later. At the growing scalar resonance $j=\sum_i l_i-l$ is even; the selection rule is reversed. The lower-order horizon branch need not be analytic under mass reversal.

At fixed $n=4$ one must include, in addition to the minimal worldline plus nonlinear bulk gravity, one insertion of a previously matched degree-four Love vertex, with its diffeomorphism completion and bulk and mass dressings. A single additional mass is not a general count: a dimension $J_v=\sum_{v}l_i+1$ lower vertex dressed to mass dimension $J=\sum_{i=1}^4l_i+l+1$ needs net extra mass dimension $J-J_v$, which depends on the internal multipole and the derivatives on the external fields. One more *tide* is not one more *power of mass*. Terms obtained by propagating previously matched multipoles or by changing the higher-order applied tide are not evidence for a new contact operator. In particular at cubic order a growing logarithm renormalizes the external tide, not the Love coefficient. The field of a regulated minimal point mass in a common gauge must also be subtracted to determine a *finite* analytic quintic Wilson coefficient. The cubic parity-defect formula $I_l/2$ does not make this subtraction at fourth order. See arXiv:2612.04246, Eq. (spurion), paragraph “Logarithm and Love number” and App. on the decaying term; arXiv:2611.25059, Secs. “Matching the response” and “Discussion”.

For the $E_2^3 E_3^2$ (nominal 16PN) probe $J=13$: the nonzero cubic $E_2^2 E_3\to j=3,5$ subchannels have $J_v=11,13$, so their possible dressings need respectively **two and zero** additional powers of $M$. For $E_2^3 B_2^2$ (nominal 15PN), $J=11$, and the nonzero $E_2^2 B_2\to j=2,4$ subchannels have $J_v=9,11$, again requiring two and zero powers. This dimensional count includes the tree coupling of a cubic induced field to one more applied tide; it does not calculate the finite contributions of the individual diagrams. Powers of $M$ are not quantum loop order.

## Diagnostic that does not confuse growing and decaying logarithms

Write $p=x^2-1$, $T_l=x^l+\cdots$, $D_l=x^{-l-1}/(2l+1)+\cdots$, $p\,\mathrm{Wr}(T_l,D_l)=-1$, and $Z=\log(x+1)$. The angular projection of the master source is $S=S_1 Z+S_0$. The coefficient of the logarithm inherited from a cubic homogeneous growing field times a linear tide is an ordinary **quadratic** forced profile $P$ with $\mathcal L_l P=S_1$; the algorithm checks polynomiality rather than presupposing it. Subtract $P Z$; the remaining source is $R=S_0-2(x-1)P'-P$. Then

$$ (p\,\mathrm{Wr}(T_l,y-PZ))'=T_l R,\qquad
[D_l\log x]\,y=-[x^{-1}]\,T_l R. $$

The second identity follows by integrating the Laurent series at infinity: only the $x^{-1}$ coefficient creates a logarithm in the Wronskian. A growing $T_l\log x$ produces no logarithm in this Wronskian. The polynomial $PZ$ contains no inverse power multiplying $\log x$. Adding a homogeneous polynomial to $P$ shifts $T_lR$ by a polynomial, so the diagnostic is independent of that choice. For a seed with polynomial lower orders, regularity at both horizons of the weighted source implies it is polynomial (when its only possible poles are at $x=\pm1$), so this diagnostic is zero. This last inference is not valid for logarithmic lower orders or for an individual projected cubic subkey with other modes unchecked.

## Conventions and verification boundary

Seeds are specified in the unnormalized harmonics $(1-u^2)^{|m|/2} (d/du)^{|m|}P_l(u)e^{im\varphi}$ without Condon–Shortley factors, with ordinary monomial coefficients, not divided powers. Complex monomials test the polarized real response. Any rational below is in this normalization. Finite growing homogeneous data in a cubic inversion must be kept the same in all comparisons. The $\ell=0,1$ polar gauge is $K=0$, with residual monopole/dipole data fixed separately, not by using $T_l$ below $l=2$.


## Exact results

**No decaying logarithm in either candidate sector.** At the stated derivative order every coefficient of the scalar $D_l\log x$ in the maps $E_2^3 E_3\to\phi_3$ and $E_2^3 B_2\to\beta_2$ vanishes. This tests all angular directions, not just the two highlighted monomials. Equivalently there is no net local quintic running visible through these projections after removing the polynomial profile multiplying the running external tide. This is not a proof of absence of running at all ranks or orders. The finite fifth-degree Wilson coefficients and hence invariance or breaking of $SO(2)$ **are not determined** by this calculation.

| Incoming monomial | Output | Cubic obstructions in the nontrivial subkey | Coefficient of $x^{-l-1}$ | Coefficient of $x^{-l-1}\log x$ |
|---|---|---|---:|---:|
| $E_{21}^3 E_{3,-1}$ | $\phi_{3,2}$ | $E_{21}^2E_{3,-1}$: $I_3=-3584/297$, $I_5=8192/57915$ | $-477344/353925$ | 0 |
| $E_{21}^3 B_{2,-1}$ | $\beta_{2,2}$ | $E_{21}^2B_{2,-1}$: $I_2=-20992/315$, $I_4=12288/13475$ | $-12304/693$ | 0 |
| $E_{21}^2 B_{2,-1}^2$ | $\phi_{2,0}$ | Contains the magnetic subkey above and electric $E_{21}B_{2,-1}^2$ | $-29504/385$ | 0 |

The penultimate column gives **raw field coefficients**, not Love numbers. In the first row the corresponding raw $H_{2;3,2},K_{3,2}$ coefficients are $1320448/3893175,3369472/2335905$; in the third they are $53248/2475,9536512/121275$. Their log coefficients vanish. In the second row $\phi$ and the three-metric have no term at the target monomial by time reversal. In the additional $B_{21}^2 B_{2,-1}^2\to\phi_{2,0}$ control the ordinary and logarithmic coefficients are zero for $\phi,H_2,K$; a second zonal probe completes the $EB^4$ scalar test below. On the displayed physical modes the solver finds the exact solution without nonelementary quadratures. It checks all generated multipoles through order four, with no restriction to the displayed output when feeding a higher order.

### Why the two angular scans are complete

For $L=3$ (electric) or $L=2$ (mixed), rotate three identical quadrupoles and pair the remaining input and test against $V_L\otimes V_L$. As a representation of proper rotations, $\mathrm{Sym}^3 V_2=V_0\oplus V_2\oplus V_3\oplus V_4\oplus V_6$, with multiplicity one. The two-point pair has each spin $0,\ldots,2L$ once. A local action uses its symmetric part only, but the **raw** response need not obey input–test reciprocity. The following independent probes include its antisymmetric $J=3$ channel as well.

* Use $E_{20}^3$ times $E_{3m}$ or $B_{2m}$, for $0\le m\le L$, and project the output on $(L,m)$. All seven scalar decaying-log coefficients are zero. The nonzero even-spin components of $E_{20}^3$ are seen in $P_2^3=(2/35)P_0+(3/7)P_2+(108/385)P_4+(18/77)P_6$. The pair evaluation matrix, up to invertible normalizations of its columns, is $A_{mJ}=\frac{(2L+1)(L-m)!}{2(L+m)!}\int_{-1}^1(1-u^2)^m[P_L^{(m)}(u)]^2P_J(u)\,du$ with $J=0,2,\ldots,2L$. Its determinants are $-5/21$ for $L=2$ and $98/1287$ for $L=3$. Thus all even-$J$ coefficients vanish. In particular these tests span all three local $E_2^3 B_2^2$ and all four local $E_2^3 E_3^2$ invariants. They do not assume that a general non-axisymmetric tide is a rotation of a single zonal harmonic.
* Use $E_{21}^3$ times input $m=-1$, output $m=2$, as in the first two rows. The $J=3$ component in $E_{21}^3$ is nonzero: for $Q$ defined by $n^tQn=3n_z(n_x+i n_y)$, $n\cdot(Qn\times Q^2n)=-(27i/8)(n_x+i n_y)^3$. The pair factor $\left(\begin{smallmatrix}L&L&3\\-1&-2&3\end{smallmatrix}\right)$ is $-\sqrt{14}/14$ for $L=2$ and $+\sqrt{21}/21$ for $L=3$. Since all even channels are already zero, these remaining two zero results exclude the full raw $J=3$ log as well. No permutation-symmetry assumption about the unsubtracted field was used.

### Completing the other all-quadrupolar scalar maps

At $l_i=2$ the remaining time-even operators are $E^5$ and $EB^4$. For a single traceless symmetric input tensor $Q$, every homogeneous fourth-degree rotationally equivariant STF matrix is a linear combination of $\operatorname{tr}(Q^3)Q$ and $\operatorname{tr}(Q^2)(Q^2)_{\rm STF}$. One way to count is $\mathrm{mult}_{V_2}(\mathrm{Sym}^4V_2)=2$; these two polynomials are independent, as the following evaluations show. Equivalently diagonalize $Q$ and use its characteristic identity. For $Q=\widetilde Y_{21}+\widetilde Y_{2,-1}\propto x_{\rm Cart} z_{\rm Cart}$ one has $\operatorname{tr}Q^3=0$ but $(Q^2)_{20}\ne0$; only the monomial with two $m=+1$ and two $m=-1$ contributes to the $m=0$ output. For $Q=Y_{20}$, $\operatorname{tr}Q^3\ne0$. All four exact tests (the two $Q$ choices, for pure $E$ and pure $B$ input) give zero finite and log $x^{-3}$ coefficients in $\phi_{20}$ and satisfy the raw equations and horizon conditions. Both coefficients therefore vanish throughout the raw maps $E_2^4\to\phi_2$ and $B_2^4\to\phi_2$. Together with the complete $E_2^3 B_2\to\beta_2$ log scan this covers **every time-even all-quadrupolar degree-five action sector for the decaying-log diagnostic**. It does not fix a finite Wilson coefficient.

### Cubic-log-free data and their limits

For single ordinary $Y_{lm}$ inputs, a bounded search of the exact cubic obstruction map gives **no clean nonaxisymmetric tuple reaching the requested output** among $E_2^3 E_3$ (164 tuples), $E_2^3 B_2$ (96), and $E_2^2 B_2^2$ (128). Here “nonaxisymmetric” excludes the all-$m=0$ tuple, identical input labels are sorted, and $|\sum m_i|\le l_{\rm out}$. For each of the four possible triple submonomials one includes *all* allowed $l\ge2$, through the sum of incoming ranks, taking the magnetic equation for odd magnetic count and electric otherwise. A single nonzero $I_l$ already disqualifies a tuple, independent of $l=0,1$. This bounded statement is not a theorem about arbitrary superpositions.

A clean triaxial mixed example exists using a superposition, $E_2=eQ$, $B_2=bQ$, $Q=\widetilde Y_{22}+\widetilde Y_{2,-2}$ (Cartesian eigenvalues proportional to $1,-1,0$). Expand in the formal slots $E_+,E_-,B_+,B_-$ and identify the amplitudes only **after summing at fixed Fourier $m$ and species counts**. At degree three only $m=\pm2,\pm6$ occur; the grouped fields in all four species sectors $e^3,e^2b,eb^2,b^3$ are polynomials, with vanishing obstruction in every generated harmonic (no hidden monopole/dipole). Individual ungrouped terms need not be clean. At degree four the $e^3 b$ output with $l=2$ has only $m=0$; its exact field is

$$ \beta_{20}^{(e^3b)}=2\left(-\frac{271872}{385}x^7-\frac{4683264}{2695}x^5-\frac{4025856}{2695}x^3+\frac{216576}{55}x\right). $$

The factor 2 adds the conjugate to the $E_{22}^2 E_{2,-2}B_{2,-2}$ monomial. It has neither a finite inverse-power tail nor a response log. The clean aligned seed does not settle the finite interaction of misaligned data. For purely electric fields the all-zonal input is also obstruction-free, but does not probe generic tensors.

## Horizon and verification

A source need not be analytic at the horizon in the reduced master equation. For $h=x-1$, $S=s_{-1}/h+s_0+O(h)$ with $L=l(l+1)$, regularity requires $y_0=-s_{-1}/2$ and $s_0=(1-L)y_0$. An ansatz that always enforces $y(1)=0$ incorrectly rejects some physical electric sources. The inverter uses $t=x+1$, $Z=\log t$ and Laurent polynomials in $t$ with polynomial coefficients in $Z$, including possible $Z^2$ terms. Its fallback, if the elementary recursion does not close, is the exact convergent integral $y=y_0+T_l\int_1^x [pT_l^2]^{-1}\int_1^s T_l(S-\mathcal L_l y_0)\,dt\,ds$, with $T_l$ chosen as the regular solution (including the separate $l=0,1$ magnetic bases). Free regular tide normalizations are stated in the code. Every inversion is residual-checked by total differentiation, including the chain rule for $Z$ and exact integral atoms. The quadratic source generator is extended at quartic order by the missing $-(32/3) (\beta^{(1)})^4/p^2$ in $G_{xx}$ from $-2\cosh^2(2\beta)(\partial_x\bar\phi)^2$.

Magnetic monopoles have an additional global condition: the regular homogeneous $T_0=(x-1)/(x+1)$ carries twist flux. After solving each Fourier key with azimuthal $m=0$ and odd magnetic count, fix its $l=0$ homogeneous coefficient by requiring the spherical mean of $(1+K_h)e^{-2\phi_h}\,\beta_x(1)/\sqrt{1+H_{2h}}$ to vanish (subscript $h$ denotes evaluation at $x=1$). The coefficient changes this mean by exactly one half per unit. The $E_{21}^3 B_{2,-2}$ reciprocal control needs this correction already at cubic order: the uncorrected reduced period is $-684/35$ and the coefficient added to $T_0$ is $+684/35$. Horizon analyticity alone is not a no-NUT condition.

The intermediate monopole normalization cannot fake the logarithm in $E_2^3B_2\to\beta_2$. Coupling $b_0=(x-1)/(x+1)$ to a linear electric $T_l$ adds $8T_l/(x+1)^2+8b_0T_l^\prime=\mathcal L_l(2b_0T_l)$ to the magnetic source per unit amplitude, since $p b_0^\prime=2b_0$. The forced profile is a polynomial for $l\ge2$, hence changes neither finite nor logarithmic decaying tail.

The independent verifier reconstructs the six unprojected $R_{ij}-2\cosh^2(2\beta)\phi_i\phi_j-2\beta_i\beta_j$ equations and both Ernst scalar equations (independent block inversion and connection-difference Ricci formula), plus horizon Taylor regularity, the regular time-coordinate pole condition, and the twist period. These are identities in $x,u,Z$ through the entire requested monomial rectangle. A positive control $S=(x-1)/(x+1)^2$ gives $T_2 S=x-3+4/(x+1)$, so $[D_2\log x]=-4$ even after adding a forced growing $\mathcal L_2(T_3Z)$ to the source. The extraction does *not* return zero by construction.

## Limit of the finite matching

The pure-electric and mixed raw finite numbers above cannot be equated to an $E^5$ or $E^3 B^2$ Wilson coefficient. At odd response order a reflection defect in the scalar separates the cubic response from the minimal point mass. At even response order that projection kills the very analytic scalar term to be matched. In a common regulator the needed comparison is $\phi_{\rm BH}^{(4)}-\phi_{\rm min}^{(4)}-\phi_{\rm dressed\,Love(3)}^{(4)}$ (and its magnetic counterpart) with identical lower fields, fixed charges and input tidal jets. Products of three-tide running/growing amplitudes with ordinary lower metric functions, and the finite $D_j$ cubic responses with one additional tide, already give forced quartic inverse powers. A matched *local* quintic insertion would instead add a homogeneous decayer.

### Explicit reciprocity failure in the *finite raw coefficient*

This need for subtraction is testable without choosing a regulator. Fix $E_{21}^3$ and call the raw scalar $x^{-L-1}$ coefficient $A$ for input $m=-1$, output $m=+2$, and $B$ for input $m=-2$, output $m=+1$. The rank-$L$ input and test legs of a local action with two identical such legs must interchange. Multiplying by the angular test leg uses $\int\widetilde Y_{Lm}\widetilde Y_{L,-m}\,d\Omega=4\pi(L+m)!/[(2L+1)(L-m)!]$ for $m\ge0$; all radial and variational factors are the same in these two probes. Reciprocity therefore requires $10A-B=0$ for $L=3$ and $4A-B=0$ for $L=2$. Instead the exact results are

| Pair of rank-$L$ legs | $A$ | $B$ | Required-zero combination |
|---|---:|---:|---:|
| $E_3,E_3$ | $-477344/353925$ | $1290464/353925$ | $10A-B=-551264/32175$ |
| $B_2,B_2$ | $-12304/693$ | $3200/99$ | $4A-B=-23872/231$ |

Both exchanged configurations satisfy all eight unprojected equations and the regularity/flux checks, and have zero decaying log. Hence these raw finite coefficients **cannot by themselves be the Hessian of any local quintic action**, not even one that breaks $SO(2)$. Antisymmetrization identifies contamination; it does not determine the symmetric part of the subtraction or of the matched coupling.

Why a four-dimensional output-rank regulator is not automatically a calculation of the finite MS subtraction: let $a=-l-1$, continue $\nu=l+\epsilon$, and let the regulated source at resonance be $s_0+\epsilon c+\cdots$. Dividing by $a(a+1)-\nu(\nu+1)$ gives $-s_0/[(2l+1)\epsilon]-c/(2l+1)+s_0/(2l+1)^2+\cdots$. Even $s_0=0$ leaves an undetermined finite term. Exact four-dimensional values do not encode $c$. The same issue arises from evanescent components in the physical generic-dimensional prescription; in the magnetic sector even the scalar twist duality is specific to four dimensions. This example does not show that the coefficients are intrinsically unknowable: it identifies the missing regulated EFT source/finite normalization. A calculation of that subtraction, or a separately proved prescription with equivalent finite normalization, is needed before claiming a nonzero **or zero** finite quintic Wilson coefficient.

## A possible extension, not used as a matching theorem

There is a useful reason to test whether the same zero running extends to other ranks. In a radial ADM decomposition of the three-metric let $q_{AB}=p(1+K)\Omega_{AB}$, with lapse $N$ and shift finite at $p=0$. On a field truncated at degree two, $\phi_1,\beta_1$ contain a factor $p$, and regular polynomial solutions with $\beta_2,h_1^{(2)}=O(p)$ make the only potential background pole of the ADM bulk action proportional to $(1+K)[(p')^2/2-2\cosh^2(2\beta)]/(Np)$. The background cancellation is $(p')^2/2-2=2p$. Under these divisibility assumptions the coefficientwise radial bulk density is therefore polynomial. For an action stationary under admissible variations with *fixed finite-wall Dirichlet data*, evaluating the degree-five action needs only the perturbations through degree two: the omitted field is $O(\varepsilon^3)$ and the error in the stationary action starts at degree six. Neither premise authorizes discarding the bolt/inner boundary term, the regulated point-particle origin, or the boundary map between fixed wall data and asymptotic growing tidal jets. In particular an odd radial polynomial need not integrate to zero on $[0,1]$. This observation is not a proof of all-rank zero running and supplies no finite Love number.

## Reproduction

Run from the paper repository using the specified SymRS interpreter (no generated data files):

```sh
python -B src/quartic_d5.py angular-basis
python -B src/quartic_d5.py electric --profiles
python -B src/quartic_d5.py mixed-polar --profiles
python -B src/quartic_d5.py aligned --profiles
python -B verification/sec7_quartic_d5_audit.py aligned-cubic
python -B verification/sec7_quartic_d5_audit.py angular-basis
python -B verification/sec7_quartic_d5_audit.py mixed-reciprocal
python -B verification/sec7_quartic_d5_audit.py electric
python -B verification/sec7_quartic_d5_audit.py mixed
python -B verification/sec7_quartic_d5_audit.py response-controls
```
