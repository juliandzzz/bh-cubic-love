# Stationary Schwarzschild cubic Love numbers

The exact moment, radial, and crossing formulas are in [`general_multipole.py`](../src/general_multipole.py). There are **six** nonzero mixed species assignments through 15PN: one at 12PN and five at 14PN. There is no 13PN or 15PN mixed contact. Pure electric and magnetic coefficients agree and appear two PN orders apart.

The electric reference conventions are from [Parra-Martinez and Podo, arXiv:2612.04246](https://arxiv.org/abs/2612.04246).

## Selection rules and coefficient conventions

Under active spatial inversion $E_l\mapsto(-1)^lE_l$ and $B_l\mapsto(-1)^{l+1}B_l$. A fixed scalar contraction thus has sign $(-1)^{\sum l_i+n_B}$. Equivalently under $O(3)$ the determinant occurs $n_B+n_\epsilon$ times, and complete contraction forces $n_\epsilon\equiv\sum l_i\pmod2$. Counting an explicit Levi-Civita tensor again would double-count orientation. Time reversal reverses the twist so $n_B$ is even. This excludes every odd total rank, including 2223, 2225, 2234, and 2333. [`verify_odd_multipoles.py`](../scripts/verify_odd_multipoles.py) verifies their exact zero 3D projected sources and obstructions, on nonzero angular Clebsch–Gordan overlaps, with nonzero even-rank controls.

For tidal profile $t_i(n)=E_{i,L}n^L/l_i!$ (or its magnetic/complex analogue), define $Q_J=(4\pi)^{-1}\int V_{12}P_J V_{34}\,d\Omega$. Here $P_J$ is the spin-$J$ projector and $V_{ij}=t_i t_j$ for $l_i+l_j+J$ even, or $\epsilon^{AB}D_A t_iD_B t_j$ for $l_i+l_j+J$ odd. This is $\Pi_J/(4\pi)$ in Parra-Martinez–Podo; the crossing kernel is unchanged. Only spins allowed in both pairs occur; identical slots within a pair exclude odd $J$. Identical slots spanning two pairs can impose further linear relations.

For ordered ranks $(a,b,c,d)$, the angular reduced matrix element used in the average normalization is $r_{abJ}=\sqrt{(2a+1)(2b+1)(2J+1)}$ times the Wigner 3j symbol with bottom row $(0,0,0)$ in the polar sector, or times $-i\sqrt{L_aL_b}$ and the 3j symbol with bottom row $(-1,1,0)$ in the axial sector. In the phases of the paper,

$$X_{J\prime J}(13\mid24)=(-1)^{b+c}(2J+1)\begin{Bmatrix}a&b&J\\d&c&J\prime\end{Bmatrix}\frac{r_{acJ\prime}r_{bdJ\prime}}{r_{abJ}r_{cdJ}},$$

$$X_{J\prime J}(23\mid14)=(-1)^{b+c+J}(2J+1)\begin{Bmatrix}b&a&J\\d&c&J\prime\end{Bmatrix}\frac{r_{bcJ\prime}r_{adJ\prime}}{r_{abJ}r_{cdJ}}.$$

The reduced amplitudes in the denominator do not vanish on admissible spins. The polar case follows from the factorial formula for the zero-magnetic 3j symbol. For an axial pair, evaluate the bracket on the unnormalized \(m=-1,+1\) profiles and test against \(P_J\): after integrating by parts the result is proportional to \(\int_{-1}^1(1-u^2)P_a\prime P_b\prime P_J\prime\,du\). Since \(P_l\prime=C^{(3/2)}_{l-1}\), positive Gegenbauer linearization shows this is nonzero: the shifted degrees obey the triangle rule and have even sum. The two angular reduced amplitudes are therefore safe to divide by even when a particular radial axial exchange vanishes.

Let $A_J$ denote the radial contact plus all three exchanges crossed into $(12|34)$, *before* factorials for coincident tides. The real-field Wilson coefficient of $Q_J$ is $A_J/(2m)$, where $m=\prod_{(\mathrm{species},l)} n_{\mathrm{species},l}!$. In the paper’s $\Pi_J$ normalization this is $A_J/(8\pi m)$. We omit the common factor $M^{\sum l_i+1}$.

In the direct solver $Y_{lm}=N_{lm}\,\widetilde Y_{lm}$ with $N_{lm}=(-1)^{\max(m,0)}[(2l+1)(l-|m|)!/(4\pi(l+|m|)!)]^{1/2}$. The normalized-harmonic obstruction is $I_{\rm paper}=I_{\rm solver}N_{l_1m_1}N_{l_2m_2}N_{l_3m_3}/N_{l_4m_4}$, also for negative $m_i$.

For $W=E+iB$, extract the coefficient of $Q_J(W_1W_2|\bar W_3\bar W_4)$ by treating $W,\bar W$ as independent:

$$K_J = \frac{A_J(EEEE)+A_J(BBBB)-A_J(BBEE)-A_J(EEBB)+A_J(BEBE)+A_J(EBEB)+A_J(BEEB)+A_J(EBBE)}{32m_{W\bar W}}.$$

Here $m_{W\bar W}$ counts equal ranks within each charge pair. The exact Ward checks give $A_J(BBBB)=A_J(EEEE)$, equality of complementary species assignments, and $A_J(BBEE)+A_J(BEBE)+A_J(EBBE)=A_J(EEEE)$ in the tested rank domain. Hence $K_J=[A_J(EEEE)-A_J(EEBB)]/(8m_{W\bar W})$ in the tables. Equality between electric and magnetic amplitudes holds for each *crossed* $J$, not each radial diagram. In 2222 at $J=0$ the single electric exchange is $16384/315$ and the magnetic exchange is $4096/45$; their contact assignments are $4096/35$ and $-2048/35$, respectively, so adding the same-pair contact does not restore equality.

The all-rank argument is separate from the bounded numerical checks: see the chiral matching and its subtraction prescription in the [Toda obstruction proof](toda_self_dual_proof.md).

## Radial kernels and exceptional spins

Set $D=x^2-1$, $L_i=l_i(l_i+1)$, $L_J=J(J+1)$ and use monic $T_i\propto D\,d^2P_{l_i}/dx^2$. Primes denote radial derivatives. For $\mathcal L_J f=(Df\prime)\prime-(L_J+4/D)f$, its covariant polynomial inverse $G_J$ acts on $T_n$ by $1/(n(n+1)-L_J)$, with $n=J$ excluded by parity. The quadratic source is a finite linear combination of $T_n$, $n\ge2$: monicity permits triangular inversion, equivalent to projecting with the norm $N_n=2^{2n+1}(n!)^2(n-2)!(n+2)!/[(2n+1)((2n)!)^2]$. Every subsequent integral is an exact polynomial moment on $[-1,1]$.

Let $P,H,K$ be the polar quadratic $\phi,H_2,K$ and $U=D\Sigma_\phi$, $V=\Sigma_{xA,\mathrm{div}}$, $C=\Sigma_{\mathrm{tr}}$, $F=D\Sigma_{xx}$ after stripping the Gaunt factor. The linear electric $k_i$ satisfies $k_i\prime=-4T_i/D$ and $(L_i-2)k_i=4xk_i\prime+Dk_i\prime\prime$. For a magnetic pair:

$$\begin{aligned}
U_B&=8(T_1T_2)\prime,\\
V_B&=-(L_1-L_2-L_J)T_1\prime T_2-(L_2-L_1-L_J)T_1T_2\prime,\\
C_B&=-2(L_1+L_2-L_J)T_1T_2,\\
F_B&=-4DT_1\prime T_2\prime-16T_1T_2/D.
\end{aligned}$$

For an electric pair, using the polar metric lapse and angular conformal factor, the sources are

$$\begin{aligned}
U_E&=D(k_1\prime T_2\prime+k_2\prime T_1\prime)-(k_1k_2)\prime+L_2k_1T_2+L_1k_2T_1,\\
V_E&=V_B-\tfrac12L_J(k_1k_2)\prime,\qquad C_E=C_B-L_Jk_1k_2,\\
F_E&=-4DT_1\prime T_2\prime+D[(k_1k_2)\prime\prime-k_1\prime k_2\prime]+2x(k_1k_2)\prime.
\end{aligned}$$

For $J\ge2$,

$$\begin{aligned}
H&=\frac{4[(L_1-L_2)^2-L_J(L_1+L_2)]}{L_J(L_J-2)}T_1T_2,\\
P&=G_J[H\prime/2-xH/D+2V/L_J-U],\quad K\prime=(xH-4P-2DV/L_J)/D,\\
K&=\frac{4xK\prime+DK\prime\prime-xH\prime-(L_J/2+2)H-C}{L_J-2}.
\end{aligned}$$

For $J=0,1$ use $K=0$ and $H=x^{-J-2}\int -x^{J+1}C\,dx$, choosing the polynomial primitive with zero constant. For $J=0$, $P\prime=(xH\prime+F)/4$ with the covariant primitive; for $J=1$, $P=(xH-DV)/4$. The implementation asserts $(DP\prime)\prime-L_JP-H\prime/2+U=0$ and the $xx$ constraint. In particular the $-16T_1T_2/D$ term is essential for the magnetic monopole; it comes from the quadratic $\cosh^2(2\beta)$ factor in the $xx$ stress.

For an $EE\mid BB$ or $BB\mid BB$ polar exchange, the densitized twist equation gives, with $a=K-H/2$,

$$\int\left\{D\,aT_3\prime T_4\prime+\left[\frac{4a}{D}+8P\prime+\tfrac14(L_3+L_4-L_J)H\right]T_3T_4\right\}dx.$$

The axial exchange is $-4\int DW_{12}W_{34}\,dx/[L_J(L_J-2)]$, where $W_{ij}=T_i T_j\prime-T_i\prime T_j$. The sign results from integration by parts on the axial metric perturbation, and a reversal of the sphere orientation changes both angular vertices and therefore cancels. At $J<2$ this branch is absent: the triangle and axial parity force equal ranks and a zero Wronskian. Mixed $EB\mid EB$ and $EB\mid BE$ exchanges are purely polar: $\int s_{E|B}G_Js_{E|B}\,dx$ with a vertex for each pair,

$$s_{i|j}=-(D k_i T_j\prime)\prime+(4k_i/D+8T_i\prime)T_j.$$

The angular part of the densitized twist Laplacian has no linear $K$ term, so there is no additional $L_J k_iT_j$ term. The $EE\mid BB$ polar contact is

$$8\int [DT_1\prime T_2\prime+(L_1+L_2-L_J)T_1T_2/2+k_1T_2\prime+k_2T_1\prime]T_3T_4\,dx.$$

The $B^4$ contact is $64\int T_1T_2T_3T_4/D\,dx$ and is assigned to the polar $(12|34)$ sum only. Mixed electric responses follow by exchanging legs in the symmetric quartic form; this use of symmetry is independently checked on direct electric-leg projections.

For the $E^4$ polar exchange, let $q=k_3$, $t=T_3$, $u=T_4$, $f_{J3}=(L_J-L_3-L_4)/2$, and $f_{3J}=(L_3-L_J-L_4)/2$. The projected trace-free coefficient and residuals after cancellation of the $(Kq)\prime$ terms are

$$\begin{aligned}
H_*&=\frac{L_4(L_J+L_3)-(L_J-L_3)^2}{L_4(L_4-2)}(Hq/2-4Pt),\\
V_*&=q\prime H f_{3J}/4-2(P\prime t f_{J3}+t\prime P f_{3J}),\\
U_*&=D[(K\prime-H\prime/2)t\prime+q\prime P\prime]-HL_3t+KL_3t+qL_JP+Ht(L_J+L_3-L_4)/4.
\end{aligned}$$

The exchange is $\int u[H_*\prime/2-xH_*/D+2V_*/L_4-U_*]dx$. The $E^4$ axial exchange is

$$\frac{4}{L_J(L_J-2)}\int T_4\left[(L_2-L_1)T_1T_2T_3+2W_{12}\left(DT_3\prime+\frac{2(L_J-2)(DT_3)\prime}{(L_3-2)L_4D}\right)\right]dx.$$

The electric contact (polar only) is $\int T_4\sum_{k=1}^3[D(k_i k_j)\prime T_k\prime+2L_k k_i k_jT_k]\,dx$, with $\{i,j,k\}=\{1,2,3\}$. This formulation uses the low-spin quadratic solutions directly rather than analytic continuation in $J$.

## Pure electric and magnetic catalog

Every sorted multiset of four ranks $\ge2$ of total rank at most 12 is listed. The pure magnetic column uses the identical action with $E\to B$. A zero is either symmetry-forbidden (odd total rank) or an actual zero in a nonempty invariant space. Brackets are in the sorted pairing.

| Ranks | $E^4$ PN | $B^4$ PN | Spins and pure brackets $J:A_J$ | Cartesian coefficients | Sign |
|---|---:|---:|---|---|---|
| 2222 | 11 | 13 | $0,2,4:\ 0$ | $0$ | zero |
| 2223 | 12 | 14 | forbidden | — | parity |
| 2224 | 13 | 15 | $2,4:\ 0$ | $0$ | zero |
| 2233 | 13 | 15 | $0:7168/495,\ 2:-896/33,\ 4:-3584/405$ | $16(13,-15,-10)/1002375$ | nonnegative square |
| 2225 | 14 | 16 | forbidden | — | parity |
| 2234 | 14 | 16 | forbidden | — | parity |
| 2333 | 14 | 16 | forbidden | — | parity |
| 2226 | 15 | 17 | $4:0$ | $0$ | zero |
| 2235 | 15 | 17 | $2:-14336/32175,\ 4:7168/13365$ | $128(-4,5)/1290056625$ | indefinite |
| 2244 | 15 | 17 | $0:28672/6435,\ 2:-347648/32175,\ 4:-14336/13365$ | $32(35,-66,-10)/430018875$ | indefinite |
| 2334 | 15 | 17 | $1:8192/6435,\ 2:256/6435,\ 3:-3584/6435,\ 4:18176/1447875,\ 5:-22016/12375$ | $64(-25,-60,24)/1003377375$ | indefinite |
| 3333 | 15 | 17 | $0:7168/10725,\ 2:-1344/143,\ 4:41216/2925,\ 6:-1344/625$ | $(-2/7239375,4/868725)$ | indefinite |

Cartesian basis, in the order of the coefficient vectors:

- 2222: $(E_{ab}E_{ab})^2$; 2224: $E_{ai}E_{bi}E_{cd}E_{abcd}$; 2226: $E_{ab}E_{cd}E_{ef}E_{abcdef}$. Each has just one allowed operator before imposing the axisymmetric zero.
- 2233 and 2244, with index block $I$ of length 1 and 2, respectively: $(E_{ab}E_{ab})(E_{cdI}E_{cdI})$, $E_{ab}E_{bc}E_{aiI}E_{ciI}$, $E_{ab}E_{cd}E_{abI}E_{cdI}$. For 2233, the surviving irreducible crossed square is $448\,\mathcal M_{abcd}\mathcal M_{abcd}/1002375$, with $\mathcal M=\operatorname{STF}_{abcd}(\epsilon_{ija}E_{bi}E_{cdj})$; the other possible misalignment square at $J=2$ is absent. For 2244 the crossed squares at $J=3,5$ have opposite coefficients $-64/39092625$ and $512/86003775$ in the Cartesian STF pair convention below.
- 2235: $E_{ac}E_{cb}E_{abA}E_A$, $E_{ab}E_{cd}E_{abcI}E_{dI}$ with $|A|=3$, $|I|=2$. 2334: $E_{ab}E_{abij}E_{ikl}E_{jkl}$, $E_{ab}E_{bijk}E_{ail}E_{jkl}$, $E_{ab}E_{abi}E_{ijkl}E_{jkl}$. These sectors are nonzero and linear in a tide of a rank that occurs once, so a sign flip proves indefiniteness.
- 3333: $(E_{ijk}E_{ijk})^2$, $E_{ijk}E_{ilm}E_{jln}E_{kmn}$. The normalized second-contraction ratios are $0$ and $1/6$ on $\operatorname{Re}Y_{33}$ and $\operatorname{Im}Y_{32}$, respectively, and straddle the zero at $3/50$.

## Mixed catalog through 15PN

The pairs are $(E_a,E_b\mid B_c,B_d)$; unequal pairs also include the reversed rank assignment with $E\leftrightarrow B$. Let $o=(a+b-J)\bmod2$ and $s=(a+b-J-o)/2$. The Cartesian STF pair $[A_a B_b]_J$ has $s$ cross-contracted indices, with $\epsilon_{ijk}$ contracting one additional index of each tensor into one free index if $o=1$; STF-project all $J$ free indices. Then $C_J=[E_a E_b]_J\cdot[B_c B_d]_J$ is a minimal Cartesian basis for each row. The listed coefficients of $Q_J$ and $C_J$ are real Wilson coefficients, not radial brackets.

| PN | Rank pairs | $J$ | Coefficients of $Q_J$ | Coefficients of $C_J$ |
|---:|---|---|---|---|
| 12 | $22\mid22$ | $0,2,4$ | $(128/15,-416/15,512/135)$ | $(32/3375,-832/11025,256/42525)$ |
| 14 | $22\mid24$, $24\mid22$ | $2,4$ | $(-512/693,256/315)$ | $(-256/4584195,256/3274425)$ |
| 14 | $22\mid33$, $33\mid22$ | $0,2,4$ | $(896/495,-16/3,64/135)$ | $(32/334125,-16/19845,32/467775)$ |
| 14 | $23\mid23$ | $1,2,3,4,5$ | $(15872/4455,-304/4455,-1904/165,8528/111375,704/375)$ | $(3968/16372125,-608/3274425,-136/66825,17056/35083125,32/212625)$ |

All six mixed sectors are indefinite. The 12PN term is $-64\,V^2/6075+128\,\mathcal M_3^2/2835$ with $V=[E_2 B_2]_1$ and $\mathcal M_3=[E_2 B_2]_3$. For example, with $E=\operatorname{diag}(1,-1,0)$, $B=\operatorname{diag}(1,1,-2)$ gives $256/945$, and $B_{12}=B_{21}=1$ with other entries zero gives $-1024/42525$. Both crossed misalignment channels occur for $22\mid33$: $-128\,[E_2 B_3]_2^2/654885+1472\,[E_2 B_3]_4^2/2338875$ and likewise for the complementary assignment. Exact opposite-sign tests for $22\mid33$ are $256/1155$ on $(\widetilde Y_{20},\widetilde Y_{31}+\widetilde Y_{3,-1})$ and $-512/165$ on $(\widetilde Y_{21}+\widetilde Y_{2,-1},\widetilde Y_{31}+\widetilde Y_{3,-1})$. Replacing rank 3 by rank 4 in these two tests gives $19456/212355$ and $-100352/212355$ for pure 2244. These use the unnormalized harmonic profiles of the direct solver. The $22\mid24$, $24\mid22$, and $23\mid23$ sectors are nonzero and linear in at least one independent tide.

## Complex channel catalog

Each row is $(W_aW_b\mid\bar W_c\bar W_d)$; include the conjugate once for unequal rank pairs. Terms through total rank 12 are included, so the pure catalogs are recovered even when the mixed components of the same invariant first enter at 16PN. Only common spins compatible with identical fields within a pair are displayed.

For the complete balanced action at fixed multiset of ranks, every nonzero multiset admits both signs. The mixed sign witnesses suffice for 2222 and 2233 with the other species set to zero; 2224 is linear in the rank-4 tide. For 2235, 2244, 2334, and 3333 the pure-electric restriction already has both signs.
The balanced basis has additional exact zeros: $J=0$ in the $22\mid33$ and $22\mid44$ pairs, $J=1$ in $23\mid34$, and the entire $22\mid26$ sector.

| Rank pairs | $J$ | $K_J$ |
|---|---|---|
| $22\mid22$ | $(0,2,4)$ | $(-32/15, 104/15, -128/135)$ |
| $22\mid24$ | $(2,4)$ | $(128/693, -64/315)$ |
| $22\mid33$ | $(0,2,4)$ | $(0, 16/33, -32/81)$ |
| $23\mid23$ | $(1,2,3,4,5)$ | $(-256/135, 8/165, 2408/495, 2936/111375, -416/1125)$ |
| $22\mid26$ | $(4)$ | $(0)$ |
| $22\mid35$ | $(2,4)$ | $(128/6435, -64/2673)$ |
| $23\mid25$ | $(3,4,5)$ | $(2176/19305, -256/394875, -4352/37125)$ |
| $22\mid44$ | $(0,2,4)$ | $(0, 1728/35035, -640/14553)$ |
| $24\mid24$ | $(2,3,4,5,6)$ | $(-3456/7007, 4256/482625, 1257632/875875, 133664/23648625, -103424/606375)$ |
| $23\mid34$ | $(1,2,3,4,5)$ | $(0, 512/135135, 128/273, -8192/10135125, -128/375)$ |
| $24\mid33$ | $(2,4,6)$ | $(-2368/9009, 53696/225225, 1024/12375)$ |
| $33\mid33$ | $(0,2,4,6)$ | $(-64/525, 1292/15015, 353456/675675, -13148/144375)$ |

## Raw Cartesian contraction basis

An ordered contraction graph $(n_{12},n_{13},n_{14},n_{23},n_{24},n_{34})$ means $n_{ij}$ distinct dummy indices shared by tensors $i,j$, with each tensor STF. This notation fixes the full contraction without CG or STF projection factors. The basis uses the ancillary `operators.wl` order (most contractions inside chosen pairs first), with equal-leg permutations performed within each species or charge.

The complex and mixed coefficients below use the same graph lists. For an unequal pair the reversed real species assignment has the same mixed coefficients with the two pairs exchanged.

| Rank pairs | Graphs (six edge counts per graph) | Complex coefficients | Real mixed coefficients through 15PN |
|---|---|---|---|
| $22\mid22$ | `200002`, `110011`, `020020` | $(-56/6075, 304/14175, -64/42525)$ | $(224/6075, -1216/14175, 256/42525)$ |
| $22\mid24$ | `101012`, `011021` | $(64/3274425, -64/3274425)$ | $(-256/3274425, 256/3274425)$ |
| $22\mid26$ | `002022` | $(0)$ | — |
| $22\mid33$ | `200003`, `110012`, `020021` | $(-64/1403325, 16/93555, -16/280665)$ | $(304/779625, -16/17325, 32/467775)$ |
| $22\mid35$ | `101013`, `011022` | $(128/1806079275, -32/361215855)$ | — |
| $22\mid44$ | `200004`, `110013`, `020022` | $(-544/3277699425, 64/99324225, -32/131107977)$ | — |
| $23\mid23$ | `200012`, `110021`, `101111`, `020030`, `002210` | $(-2792/7016625, 208/637875, 3184/7016625, 8/111375, -712/7016625)$ | $(2416/2338875, -832/637875, -9376/7016625, 304/1002375, -1072/7016625)$ |
| $23\mid25$ | `101022`, `011031`, `002121` | $(32/74631375, -2432/9030396375, -64/694645875)$ | — |
| $23\mid34$ | `200013`, `110022`, `101112`, `020031`, `002211` | $(-14752/7023641625, 25888/7023641625, 2048/540280125, -7552/7023641625, -7232/7023641625)$ | — |
| $24\mid24$ | `200022`, `110031`, `101121`, `020040`, `002220` | $(-45728/13408770375, 360896/147496474125, 637696/147496474125, 114272/147496474125, -172448/147496474125)$ | — |
| $24\mid33$ | `200112`, `110121`, `020130` | $(-1616/1003377375, 3904/2341213875, 256/1003377375)$ | — |
| $33\mid33$ | `300003`, `210012`, `120021`, `030030` | $(84296/35118208125, -10144/780404625, 19652/2341213875, -13148/35118208125)$ | — |

## Natural scales

With an unnormalized harmonic tuple $m_1,m_2,m_3,-m_{\rm out}$, $\hat k = \sum_J A_J Q_J/[2(2l_4+1)\nu\sum_{J\,\mathrm{polar}} Q_J]$. Here $\nu$ divides out repeated identical *amplitudes* as in the paper’s $p^2q$ and $p^3$ probes; $R_{\rm nat}/M=|\hat k|^{1/(\sum l_i+1)}$. This is independent of harmonic normalization but **probe dependent**. Zero sectors have no nonzero scale. The pure magnetic values equal the pure electric values on the same modes.

| Sector | $m_1,m_2,m_3,-m_{\rm out}$ | $\nu$ | Exact $\hat k$ | $R_{\rm nat}/M$ |
|---|---|---:|---:|---:|
| Pure 2233 | $(1,1,1,-3)$ | 2 | $32/45$ | 0.969 |
| Pure 2235 | $(2,2,0,-4)$ | 2 | $1792/147015$ | 0.712 |
| Pure 2244 | $(1,1,2,-4)$ | 2 | $448/2025$ | 0.890 |
| Pure 2334 | $(0,2,2,-4)$ | 2 | $-512/4455$ | 0.847 |
| Pure 3333 | $(1,1,1,-3)$ | 6 | $-32/45$ | 0.974 |
| Mixed $22\mid22$ | $(1,0,0,-1)$ | 1 | $-128/225$ | 0.939 |
| Mixed $22\mid24$ and complementary | $(1,0,0,-1)$ (canonical rank order) | 1 | $128/2835$ | 0.755 |
| Mixed $22\mid33$ and complementary | $(1,0,0,-1)$ (canonical rank order) | 1 | $-8/21$ | 0.916 |
| Mixed $23\mid23$ | $(1,0,0,-1)$ | 1 | $-184/315$ | 0.952 |

## Verification and infinite families

Run the scripts with `python -B` from the project directory. [`sec5_catalog_general.py`](../verification/sec5_catalog_general.py) checks exact Ward vectors, 6j transformations, and 195 direct 3D GR projections in 62 species/rank sectors, covering every nominal PN family and the four-distinct-rank 2345 test. All odd-total-rank species assignments receive a direct zero probe. For each permitted sector, the projection rows span the space of rotational invariants after symmetrization over identical legs, and one additional row is checked. [`sec5_catalog_mixed.py`](../verification/sec5_catalog_mixed.py) checks 82 direct GR projections in the independent paired Cartesian basis, including each possible response species/rank in the 12PN and 14PN mixed actions. [`sec5_catalog_summary.py`](../verification/sec5_catalog_summary.py) fits the raw Cartesian basis and certifies its rank with rational STF tensors.
The Cartesian verifier also certifies four crossed-square decompositions by exact identities on the full harmonic polarization set.

The [symbolic families](multipole_families.md) give the rational functions for $(2,2;ℓ,ℓ)$ and $(2,2;ℓ,ℓ+2)$, including all oriented mixed species, the magnetic/electric identity, and $K_J$. The $(2,2;ℓ,ℓ+1)$ family is excluded by parity. The exact proof factors out the monic radial norm $N_l$ before taking rational functions of rank.
[`verify_multipole_families.py`](../verification/sec5_infinite_families.py) proves the identities at symbolic rank by finite-width Gegenbauer/Racah reduction, with the low-rank regime discharged by exact independent polynomial/Wigner kernels. The degree-by-degree cross-check covers all eight species orderings and balanced coefficients at $l=2,\ldots,12,17$.

In particular, for $ℓ≥3$ the diagonal balanced coefficients are $K_0=0$, $K_2/N_l=945(L-2)/[2(4L-15)(4L-3)]$, and $K_4/N_l=-350/[3(4L-3)]$, where $L=ℓ(ℓ+1)$. For the separated family, with $y=ℓ(ℓ+3)$, $K_2/N_{l+2}=210/(4y-7)$ and $K_4/N_{l+2}=-70/y$.
It separately substitutes the complex fields into the action and recovers every pure electric and real mixed coefficient in the total-rank-12 catalog, including the unequal-pair conjugates. This cross-check fixes the relative signs in the complex extraction.
A separate exact check on rational Cartesian tensors reproduced all eight pure Cartesian basis rows, including the three null sectors. A direct rank-6 output probe with three identical rank-2 tides verified the last null sector for both electric and magnetic inputs.
[`verify_reference_stf.py`](../scripts/verify_reference_stf.py) evaluates the literal arithmetic bodies of the Wolfram ancillary with its exact Gegenbauer and recoupling rules. The reference brackets match both independently computed real sectors exactly: 45 brackets over 11 core/example rank orderings (including 2345), plus 18 brackets over the six additional printed separated-family examples through $l=9$. The ancillary is an algorithm rather than a finite stored table; these counts refer to the tested domain.
The default integrated reference CLI passed 90 exact electric/magnetic comparisons (45 brackets in each sector), 34 independent Cartesian channel-operator checks, all 16 printed coefficient entries counting the three null rows, and two direct-solver normalization checks including a negative magnetic quantum number.
The coaxial axisymmetric test ($m_i=0$ in every slot) is exactly zero in all 36 allowed real species/rank cases through total rank 12, and the corresponding balanced projections also vanish.
