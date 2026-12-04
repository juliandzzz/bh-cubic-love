# The monopole and dipole are exactly diagonal in tidal rank

For all integers $a,c\ge2$, in the mass-stripped, angular-average Wilson convention,

$$\begin{aligned}
 K_0(aa\mid cc)&=-\frac{L_a(2a+1)}{16}N_a^2\,\delta_{ac},\\
 K_1(a,a+1\mid c,c+1)&=-\frac{a(a+2)(2a+1)(2a+3)}{8(a+1)}N_aN_{a+1}\,\delta_{ac},\qquad L_j=j(j+1).
\end{aligned}\tag{1}$$

These are **all** the independent balanced $J=0,1$ channels. The triangle bound gives equal ranks within each pair at $J=0$ and equal or adjacent ranks at $J=1$. The odd-spin coupling of two identical same-charge slots is antisymmetric and vanishes on the Bose-symmetric pair. Order the two remaining adjacent pairs increasingly. Their total rank is even.

**Mechanism.** A product of two radial Legendre derivatives has precisely the *odd* spectrum of the angular two-spin Casimir, while the crossed polar angular weights are the spectral measure on its *even* block. The Cauchy transform of that measure has zeros at every odd eigenvalue. They cancel the simple Green poles in the Hessian. At double poles the free lapse and shear cancel, except for the radial mode $n=1$: it has a lapse but no shear. Its coefficient in a product is an ordinary orthogonal inner product, hence requires equal ranks. What is special about the two direct projections is that their recoupling weights are constant or affine in the crossed Casimir. The remaining local integrand is zero for the monopole and an explicit endpoint derivative for the dipole. Neither the direct dipole nor the crossed exchanges vanish separately in general.

## 1. Radial and angular normalizations

Put $D=x^2-1$, $P_i(1)=1$ for the Legendre polynomial, $f_i=P_i'$, $e_i=Df_i$, and

$$T_i=c_i D f_i',\quad c_i=\frac{2^i i!(i-2)!}{(2i)!},\qquad N_i=\int_{-1}^1T_i^2=\frac{2c_i^2 L_i(L_i-2)}{2i+1}.\tag{2}$$

In factorial form $N_i=2^{2i+1}(i!)^2(i-2)!(i+2)!/[(2i+1)((2i)!)^2]$. Use $(D f_i)'=L_iP_i$ and $(D^2 f_i')'=(L_i-2)D f_i$. Twice integrating by parts, or using the associated Legendre norm, gives (2). We strip one $c_i$ per external slot until the last step. All radial integrals below are over the auxiliary interval $[-1,1]$. Nothing here assumes a regular extension of the physical spacetime across both endpoints.

For a crossed pair of ranks $(u,v)$ ($W_u,\bar W_v$), write $A=L_u$, $C=L_v$, $s=A+C$, $d=C-A$. Let $G_j$ and $H_n$ be the coefficients in

$$P_uP_v=\sum_{j\in E}G_j P_j,\qquad f_u f_v=\sum_{n\in O}H_n f_n,\qquad \omega_n=L_n H_n.\tag{3}$$

Here $E=\{|u-v|,|u-v|+2,\ldots,u+v\}$ and $O=\{|u-v|+1,|u-v|+3,\ldots,u+v-1\}$; “even” and “odd” refer to parity of $u+v+j$, not of $j$. For harmonics orthonormal in $d\Omega/(4\pi)$ the weights are

$$G_j=(2j+1)\begin{pmatrix}u&v&j\\0&0&0\end{pmatrix}^{\!2},\qquad \omega_n=AC(2n+1)\begin{pmatrix}u&v&n\\-1&1&0\end{pmatrix}^{\!2}.\tag{4}$$

For the first identity use the scalar addition theorem (or product rule for harmonics). To see the second with its sign and normalization, take the normalized $m=1,-1$ harmonics, namely $-\sqrt{(2u+1)/A}\sqrt{-D}f_u e^{i\phi}$ and $+\sqrt{(2v+1)/C}\sqrt{-D}f_v e^{-i\phi}$ in coordinates $(x=\cos\theta,\phi)$. Their oriented sphere bracket is, up to the common orientation sign, $i\sqrt{(2u+1)(2v+1)/(AC)}(D f_u f_v)'$. Project onto $\sqrt{2n+1}P_n$. Equivalently, contract two oriented brackets using the addition theorem: the mixed angular derivative kernel of $P_i(t)$ in parallel tangent frames has diagonal entries $D_t P_i''+tP_i'$ and $P_i'$, $D_t=t^2-1$. The two epsilon tensors give $(D_t f_u f_v)'$. Its $P_n$ coefficient is $L_n H_n$, and tracing the two squared reduced axial Gaunts gives (4). In particular $E$ and $O$ alternate, with strictly positive weights.

## 2. Angular projection is a low-degree insertion

For the singlet, the crossed polar/axial weights $X_{j0}$ in either crossing are $G_j,\omega_j$ of $(a,c)$: contracting the direct singlet traces gives the normalized scalar/bracket addition kernels just considered. For the dipole write $b=a+1$, $e=c+1$, $h=a+c$, $g=c-a$, $\eta=2be$. The weights in the **ordered** crossed pairings of [the angular kernel](../src/general_multipole.py) are

| crossed pairs $i\mid k$ | $p(z)$ | $q(z)$ |
|---|---:|---:|
| $(a,c)\mid(b,e)$ | $L_{h+1}-z$ | $L_{h+2}-z$ |
| $(b,c)\mid(a,e)$ | $z-L_{g-1}$ | $z-L_g$ |

Specifically $X_{j1}=p(L_j)G_j/\eta$ on $E$ and $q(L_j)\omega_j/\eta$ on $O$, using the **left** mixed pair $i$ in (3). Here $L_g=g(g+1)$ even for negative $g$. Noncommon endpoint weights vanish. For $J=0$ use $p=q=1$, $\eta=1$.

**Proof of the table.** The vector addition kernel for multiplication by a unit dipole between ranks $a$ and $b$ is

$$V_a(n,m)=P_b'(t)m-P_a'(t)n,\qquad t=n\cdot m.$$

Indeed, if $Y_{ai}$ is a real orthonormal basis and $C^{ab}_{ij}=\langle nY_{ai}Y_{bj}\rangle$, then $V_a=\sum C^{ab}_{ij}Y_{ai}(n)Y_{bj}(m)$. Projecting $(2a+1)mP_a(t)$ onto rank $b$ gives the displayed expression: its complementary rank $a-1$ component is $P_a'(t)n-P_{a-1}'(t)m$, and the Legendre derivative recurrence gives their sum. For example $-\Delta_m(mR)=m\mathcal B R-2nR'$ and $-\Delta_m(nS)=n\mathcal L S$, with the scalar operators defined below. With $f_{a+1}'=(a+2)f_a+t f_a'$ this gives eigenvalue $L_{a+1}$ for the first vector; the other satisfies the rank-$a-1$ equation in the same way. At $n=m$, $V_a(n,n)=bn$. Thus $\sum C^{ab}_{ij,\alpha} C^{ab}_{ij,\beta}=b\delta_{\alpha\beta}/3$ by rotational invariance and angular integration. The squared norm of the direct tensor $Q_1=3 C^{ab}\cdot C^{ce}$ is $3be$, and the numerator of its projection carries $3$. Hence divide the contracted kernels by $be$, not $3be$.

In the first crossing the scalar kernel $V_a(n,m)\cdot V_c(n,m)$ is $be P_aP_c-D_t f_a f_c$; in the second, interchange $n,m$ in the first factor to obtain $beP_bP_c+D_t f_b f_c$. Use $\mathcal L(P_uP_v)=sP_uP_v+2D_t f_u f_v$ with $\mathcal L=\partial_t D_t\partial_t$ in the sense $\mathcal L y=(D_t y')'$. This gives the $p/2$ factors. For the two oriented brackets, if $V=R(t)m+S(t)n$, contracting its mixed derivatives with those of $\widetilde V=\widetilde Rm+\widetilde Sn$ gives

$$\big[D_t(R'\widetilde R'+S'\widetilde S'+t(R'\widetilde S'+S'\widetilde R'))\big]'.$$

This follows by the same two epsilon contractions as in (4), differentiating the endpoint vectors as well as $R,S$; the verifier checks the mixed tangent-frame identity. The expression in parentheses is $(b+1)(e+1)f_af_c-D_t f_a'f_c'$ in the first crossing and $(b-1)(e+1)f_bf_c+D_t f_b'f_c'$ in the second. Use

$$\mathcal B=D_t\partial_t^2+4t\partial_t+2,\qquad \mathcal B f_n=L_n f_n,\qquad \mathcal B(f_u f_v)=(s-2)f_uf_v+2D_t f_u'f_v'.$$

Finally $(D_t f_n)'=L_nP_n$ gives $q/2$ and the table, including the orientation of the second crossing.

## 3. The two spectra are complementary blocks of one Casimir

Let $z$ be a formal spectral parameter and define the rational functions

$$F(z)=\sum_{j\in E}\frac{G_j}{z-L_j}=\frac{\prod_{n\in O}(z-L_n)}{\prod_{j\in E}(z-L_j)},\qquad \Omega(z)=\sum_{n\in O}\frac{\omega_n}{z-L_n}=\frac{z-s-1/F(z)}{4}.\tag{5}$$

To prove both identities, act with the total angular Casimir on $|u,m;v,-m\rangle$. In the magnetic basis it is tridiagonal with diagonal $s-2m^2$ and positive off-diagonal $\sqrt{(A-m(m+1))(C-m(m+1))}$. Reflection $m\leftrightarrow-m$ splits the chain. The reflection-even block contains $m=0$; deleting that site leaves precisely the reflection-odd block. The two spectra are $L_j$ on $E$ and $L_n$ on $O$ by the Clebsch–Gordan reflection sign. The diagonal resolvent at $0$ has weights $G_j$; its determinant minor gives the product. The link to the folded $m=1$ site has square $2AC$, and the odd-block spectral weights there are $2\omega_n/(AC)$ by (4). Its Schur complement gives the second identity. In particular

$$F(L_n)=0,\qquad F'(L_n)=-1/(4\omega_n).\tag{6}$$

For *both* dipole crossings the right mixed pair has $F_k/F_i=p/q$; this follows immediately by adding or removing the endpoint factors in (5), and includes $g=0$ where the ratio is one. Thus $pF_i=qF_k$ vanishes at every odd radial node of **either** pair. This is the reason to use $pF_i$, including its constant at infinity if $p$ is affine, rather than only the proper part of the weighted resolvent.

## 4. Poles of the native Toda exchange

Use the [polarized bulk Hessian](toda_mhv_kernel.md), Eqs. (5)–(7) there, or [its implementation](../src/toda_mhv.py). For a native pair $(u,v)$ use the following unmonic radial fields (the letter $U$ is area, not the angular Casimir):

$$U=-2D f_u,\quad l=-(C-2)D f_v,\quad b_0=-D f_v',\quad t_0=-2 f_v+2xb_0,\quad W(U,l)=Ul'-U'l.$$

Write $S=f_u f_v$. Its crossed polar lapse and the two vector currents are

$$\begin{aligned}
v(z)&=2C(C-2)D\sum_{n\in O}\frac{H_n f_n}{z-L_n},\\
J_A(z)&=W(U,l)-(z+d-2)U b_0,\\
J_P(z)&=z W(D,v(z))+g_zW(U,l)-2U b_0[g_z(g_z-1)-Cz/2],\quad g_z=(z+d)/2.
\end{aligned}\tag{7}$$

The first equation follows by applying $D\partial_x^2-z$ to $D f_n$ in the source $-U l''$. For two mixed pairs $i,k$, put $M_i(y)=2U_i''l_i y-U_i l_i' y'+g_{z,i} b_{0,i}W(U_i,y)-t_{0,i}U_i y''$ and define the rational-in-$z$ integrands

$$\begin{aligned}
 E_A(z)&=\frac{J_{A,i}(z)J_{A,k}(z)}{D z(z-2)},\\
 E_P(z)&=\frac{J_{P,i}(z)J_{P,k}(z)}{D z(z-2)}+M_i(v_k)+M_k(v_i)+4v_i v_k-D v_i'v_k'.
\end{aligned}\tag{8}$$

Their integrals evaluated at angular nodes are precisely the crossed brackets, with the physical shift set to zero at $j=0,1$ (the removable cases are audited below). The direct bracket is zero at $J=0$ and is included in §5 at $J=1$.

Extract the desired sum over angular nodes by summing residues of
$$(pF_i)\int E_P+(q\Omega_i)\int E_A.\tag{9}$$
Concretely it equals the coefficient of $z^{-1}$ at infinity minus the residues not belonging to the angular sum, divided by $\eta$. Everything is rational with finitely many poles, so no contour prescription or order-of-limits assumption is involved. At $z=L_n$, $pF_i$ has a zero. This removes every simple radial pole. At a *shared* $n$ only the coefficient of the possible double pole matters. Apart from the two lapse residues, this coefficient is

$$B_n=\int\left[4e_n^2-D(e_n')^2+\frac{L_n}{L_n-2}\frac{W(D,e_n)^2}{D}\right]=0\qquad(n\ge2).\tag{10}$$

This is a dynamical cancellation: the last term is the free shift, not an angular selection rule. To verify it, $D e_n''=L_ne_n$. With $z=L_n$, subtract the derivative of $2D e_n e_n'-2(z+1)x e_n^2$ from $(z-2)$ times the integrand; the remainder is $(8z-6+4z/D)e_n^2$. The derivative integrates to zero. Since $e_n=z(P_{n+1}-P_{n-1})/(2n+1)$, $\int e_n^2=4z^2/[(2n+1)(4z-3)]$, while $\int e_n^2/D=-2z/(2n+1)$. This proves (10). For $n=1$ instead $e_1=D$, $W(D,D)=0$ and there is **no** compensating shift. The double-pole coefficient is proportional to $B_1=\int(4D^2-DD'^2)=16/3$.

### Fixed angular poles are not additional anomalies

At $z=0$, $J_P=dJ_A/2$. At $z=2$ and $d\ne0$, one has $J_P=\rho J_A/(2d)$ with $\rho=d^2-2s$. Indeed $[D^2(f_u f_v'-f_u' f_v)]'=d D S$; expand $S$ in (3) and use $(D^2 f_n')'=(L_n-2)D f_n$. This gives $W(D,v(2))=-C W(U,l)/d$. Inserting in (7) gives the ratio. When $d=0$ the two profiles coincide, and $J_A(2)=0$ identically, even though $v$ itself has an $n=1$ pole. That pole does not enter $W(D,v)$.

Let $m=|u-v|$. The products (5) telescope to $F(0)=-1/|d|$ for $m>0$ and $F(2)=-|d|/\rho$ for $m>1$, with $\rho=(m^2-1)((u+v+1)^2-1)$. Alternatively start from $v=0$ or $u=0$ and increase both ranks by one in the product. At a regular fixed node $t=0,2$ the current ratio for each pair is therefore $-\mathrm{sgn}(d)/(2F(t))$. If the two $d$ have equal signs, $pF_i=qF_k$ implies that the residue from $pF_iE_P$ cancels that from $-qE_A/(4F_i)$ in (9). The *remaining* fixed-pole term to subtract from infinity, before the angular normalization, is exactly

$$\sum_{t=0,2}\frac{q(t)(t-s_i)}4\frac{J_{A,i}(t)J_{A,k}(t)}{D(2t-2)}.\tag{11}$$

For clarity, the following exhausts the exceptional cases; no inverse is analytically continued through a physical zero mode. At $0$ only gap zero can have an angular pole; that pair has $J_P(0)=0$. At $2$ only gap one has an angular polar pole; that pair has $\rho=0$, $J_P(2)=0$. Only gap zero has an angular axial pole there; that pair has $J_A(2)=0$. Thus if the angular node is common the appropriate product of currents has a *double* zero and its shift term extends to zero, as required in the implementation. If the node is not common, a single current zero suffices for regularity, and the corresponding weight in (9) has no pole ($pF_i=qF_k$ for polar, $q/F_i=p/F_k$ for axial). More explicitly:

* At $0$ when one member has gap zero, $pF_iE_P$ has only a genuine angular residue if the node is common; $q/F_i=p/F_k$ vanishes and removes the axial fixed residue. Neither lapse has a radial node $0$.
* At $2$ when one member has gap one, $E_P$ is regular there, and $q/F_i=p/F_k$ vanishes. When a member has gap zero, $pF_i=qF_k$ vanishes: single lapse poles and the ordinary polar vector pole contribute nothing; a *shared* double lapse pole is retained as in (10). The axial shift is regular, so its possible angular residue is the physical one. In these two crossing families a gap-zero member and a gap-one member never occur in the same crossing.
* Opposite nonzero signs of $d_i,d_k$ occur only in the second dipole crossing for $c=a$. Then both gaps are one, $p(0)=q(0)=0$, and $2$ is the adjacent case just discussed.

Consequently (11) applies without extra terms at every integer rank, except for the explicitly retained radial $n=1$ double-pole anomaly. In particular a singular $F(t)$ is never substituted into the regular-node formula.

## 5. The regular part: a zero and a boundary term

Here is an explicit algebraic certificate for the remaining part of (9). It also specifies how to check the cancellation without any rank-dependent sum. For each crossing let $R_{ik}$ be the local expression

$$R_{ik}=[z^{-1}]_{\infty}\{pF_i E_P+q\Omega_i E_A\}-\text{expression (11)}.\tag{12}$$

The coefficient means the coefficient of $1/z$ in the Laurent *expansion*, not the signed complex residue at infinity. For four moments $F=z^{-1}+s z^{-2}+(s^2+2AC)z^{-3}+[s^3+2AC(3s-2)]z^{-4}+\cdots$, and $\Omega=AC/(2z)+AC(s-2)/(2z^2)+\cdots$. These follow from the first two sites of the Jacobi chain (§3). All fields in (12) are local: $v=v_1/z+v_2/z^2+\cdots$ with $v_1=2C(C-2)D S$, $v_2=2C(C-2)D\mathcal B S$. Explicitly the coefficients of $J_P$ at powers $2,1,0,-1$ are

$$-U b_0/2,\quad W(U,l)/2+(A+1)U b_0,\quad dJ_A(0)/2+W(D,v_1),\quad W(D,v_2).\tag{13}$$

Equations (7), (8), (11)–(13) specify $R$ by multiplication alone. Terms of order $z^{-2}$ or smaller in $E_P,E_A$ cannot enter (12). The two terms quadratic solely in $v$ start at that order. In $M_i(v_k)$ one needs the constant $b_{0,i}W(U_i,v_{1,k})/2$ and the coefficient of $1/z$,

$$2U_i''l_i v_{1,k}-U_i l_i'v_{1,k}'-t_{0,i}U_i v_{1,k}''+b_{0,i}W(U_i,v_{2,k}+d_i v_{1,k})/2.$$

**Monopole.** Each crossing has $i=k$ and $p=q=1$. Put $B=U b_0$, $W=W(U,l)$, $V=v_1$. Expanding (12) gives

$$R_{ii}=\frac{B[C(C-2)B-CW-W(D,V)]+D b_0W(U,V)}{D}=0.$$

Indeed $-B W(D,V)+D b_0W(U,V)=-D^2 b_0(U/D)'V$ and $C(C-2)B-CW=2C(C-2)D^2 f_u' f_v$. These cancel by $U=-2D f_u$. The smooth part vanishes **pointwise**, before radial integration.

**Dipole direct inverse.** Here $r=a+1$, $k=c+1$; use $P=P_a$, $p=P_a'$, $Q=P_c$, $u=P_c'$. Write the direct quadratic area as $D H$. With stripped external constants its equation is $(D\partial_x^2+4x\partial_x)H=-8 f_a f_{a+1}$. Upon integrating the derivatives off the area in the [direct bracket](../src/toda_mhv.py), the integral is $\int DH S_0$, where for the two opposite legs (subscripts $c,e=c+1$),

$$S_0=2(l_c l_e)''-l_c'l_e'-2h b_c b_e+g[b_c l_e'+b_e l_c'+(b_c l_e+b_e l_c)']-t_c l_e''-t_e l_c'',$$

with $g=k^2-1$ and $2h=(L_c-2)(L_e-2)$. Substitution gives $S_0=(D\partial_x^2+4x\partial_x)Z$, where

$$\begin{aligned}
Z={}&k^2(k-1)^3(k+1)x Q^2+k(k-1)(k+1)(3k^2-4k-5)D Q u\\
&+2(k-1)(k+1)(k^2-k-3)x D u^2-4k^2(k-1)(k+1)Q u.
\end{aligned}$$

Because $D(D\partial_x^2+4x\partial_x)y=(D^2y')'$, transfer the operator from $Z$ to $H$ with zero boundary terms. The resulting local direct integrand is $I_D=-8D f_a f_{a+1} Z$. No direct inverse remains, and the freedom to add a constant to $H$ does not change the result.

**Dipole total derivative.** Define

$$\begin{aligned}
B_r&=r^2(r-1)P^2-2rxPp-(r+1)D p^2,\\
V_k&=3k^2(k-1)x Q^2+k[k^2+7-(k^2-6k+11)x^2]Qu\\
 &\hspace{12mm}+x[k^2-3k+4-(k^2-3k+8)x^2]u^2.
\end{aligned}$$

For the two ordered crossings in §2 the local identity is

$$2rk I_D+R_{(a,c),(a+1,c+1)}+R_{(a+1,c),(a,c+1)}
=\partial_x[-8k(k-1)(k+1)D B_r V_k].\tag{14}$$

For example, (14) and the displayed $S_0$ identity can be checked solely by polynomial differentiation: replace $f_{a+1}=rP+xp$, $P_{a+1}=xP+Dp/r$ and similarly for $c$. Equivalently use independent variables $p,q=f_{a+1},u,v=f_{c+1}$ with derivation $\delta=D\partial_x$,

$$\delta x=D,\quad \delta p=(r-1)q-(r+1)xp,\quad \delta q=(r-1)xq-(r+1)p,$$

and the identical pair $(k,u,v)$. Insert (13) in (12), then apply $\delta$ to the displayed primitive in (14) and subtract $D$ times the left: the resulting polynomial in $\mathbb Q[r,k,x,p,q,u,v]$ is identically zero. The [symbolic verifier](../verification/sec4_low_spin_orthogonality.py) performs this coefficient comparison for **indeterminates** $r,k$; there are no denominators in $r-k$ or missing exceptional small ranks. Since every physical jet is regular at the endpoints, the explicit factor $D$ makes the integrated regular part zero. This last step uses the full direct term; individual dipole diagrams do not satisfy (14).

## 6. The surviving rank-one projection and Wilson coefficients

The projection onto the constant $f_1=1$ in the second product of (3) is

$$H_{uv,1}=\frac34\int_{-1}^1(-D) f_u f_v=\frac{3L_u}{2(2u+1)}\delta_{uv},\qquad \omega_{uv,1}=2H_{uv,1}.$$

This **is** the tidal inner product in another normalization: $\int T_uT_v=c_uc_v(L_v-2)\int(-D) f_u f_v$ by the derivative equation below (2). Thus the rank dependence can be written as $(\int T_aT_c)^2$ for the singlet and $(\int T_aT_c)(\int T_{a+1}T_{c+1})$ for the dipole. It is not just a numerical resemblance to a squared norm. Both crossed products must have an $n=1$ projection. This requires $a=c$ in either singlet crossing, or $a=c$ in the first dipole crossing; the second dipole crossing can never have two equal mixed pairs.

For a surviving crossing write $A=L_a$, $B=L_b$, $b=a$ (singlet) or $a+1$ (dipole), $X_L=L(L-2)$ for a Casimir value $L$, and $H_a=3A/[2(2a+1)]$, $H_b=3B/[2(2b+1)]$. The sign from **subtracting** the double-pole residue times the simple zero of $pF_i$ in (9) is positive. Its raw unmonic contribution, already divided by $\eta$, is

$$-\frac{p(2)F_i'(2)}{\eta}\frac{16}{3}(2X_AH_a)(2X_BH_b)
=\frac{p(2)}{8\eta H_a}\frac{16}{3}(2X_AH_a)(2X_BH_b).\tag{15}$$

For $J=0$ this is $4A^3(A-2)^2/(2a+1)$ **per crossing**. There are two equal crossings; restore $c_a^4$ and divide by $-8(2!)(2!)=-32$. The factorials would remain the same for $aa\mid cc$ even if $a\ne c$. For $J=1$, $p(2)=L_{2a+1}-2$ and $\eta=2(a+1)^2$ in the sole contributing crossing. Equation (15) is $4a(a+2)X_A X_B/(a+1)$; restore $c_a^2 c_{a+1}^2$ and divide by $-8$, **not** by $-16$. Repeated ranks across opposite chiralities are not repeated same-species slots. Using (2) gives exactly (1).

**Why not all spins?** The protected radial mode has nothing to do with setting each *direct* spin-zero or spin-one diagram to zero. The decisive facts are the special addition kernels of the scalar and vector projections, the vanishing free action (10), and the regular-part identities (12)–(14). On the sphere $D_{\langle A}D_{B\rangle}1=D_{\langle A}D_{B\rangle}n^i=0$; a spin-two projection already has a tracefree tensor component. Its angular insertion need not be the constant or affine table of §2, and the regular-part cancellations above do not extend to it. In fact $K_2(24\mid35)=1024/135135\ne0$. This is a counterexample to rank diagonality, not a generic nonvanishing assertion for all higher spins.

## Reproduction

From the project directory:

```sh
python -B verification/sec4_low_spin_orthogonality.py
```

The universal checks use SymRS over polynomial/rational function rings: tangent-frame contraction, fixed-pole factors, free Green identity, direct inverse transfer, the two local cancellations, and (15). Separate regression tests compare **all 162** ordered singlet/dipole entries with $2\le a,c\le10$ (external ranks through 11) to both `mhv_channels` and the real Fermi–Ernst combination `complex_channels`. They also compare 3,324 individual ordered recoupling weights to the existing crossing routine, verify both polynomial linearizations and their exact SymRS Wigner weights, and check three nonzero higher-spin controls. These finite checks test conventions and code; they are not the argument for arbitrary ranks. Thirty individual direct and recoupled dipole diagrams are additionally tested against the localized formula, including both orderings of the exceptional gaps $0,1,2$ where applicable. SymRS handles all new symbolic work, including exact Wigner symbols; to extract a rational Wigner square, expand the product before calling `as_rational()`. The two unmodified reference kernels retain their existing use of SymPy.

