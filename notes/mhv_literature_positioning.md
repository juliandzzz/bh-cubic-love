# Positioning the Schwarzschild Toda Hessian relative to gravity MHV amplitudes

## Manuscript-ready paragraph

Our use of ``MHV'' refers to a bilinear in perturbations of one chirality on a background built from tidal data of the other. In graviton scattering, Mason and Skinner~\cite{Mason:2008jy} use a fully anti-self-dual vacuum background to generate flat-space tree-level MHV amplitudes, while Adamo, Bogna, Mason and Sharma~\cite{Adamo:2025fqt} compute tree-level MHV amplitudes at arbitrary multiplicity on exact self-dual Taub--NUT. Our ``self-dual'' label applies to the tidal data, not to the full four-dimensional curvature: the fixed Weyl half $E-iB$ retains the nonzero Schwarzschild Petrov type-D eigenvalues $(-2,1,1)/[M^2(x+1)^3]$ (Eq.~\eqref{eq:chiralweyl}). The background obeys the three-dimensional dispersionless Toda equation $F_{xx}+\Delta\log F=2$; the exact off-shell transverse ADM Hessian $Q_F$ is affine in $F$ (Eqs.~\eqref{eq:toda} and \eqref{eq:QF}). Its Green pairing generates the balanced cubic Love couplings (Eqs.~\eqref{eq:IF} and \eqref{eq:KJfromToda}). These are static, horizon-regular finite-size responses matched to local worldline EFT operators, not on-shell graviton scattering amplitudes.

## Primary-text pointers

- **Lionel Mason and David Skinner, “Gravity, Twistors and the MHV Formalism.”** [arXiv:0808.3907v2](https://arxiv.org/abs/0808.3907v2), 26 October 2009; *Commun. Math. Phys.* **294**(3), 827–862 (2010), [DOI](https://doi.org/10.1007/s00220-009-0972-4). §2.2, Eqs. (8)–(11): the self-dual spin connection is flat on the fully ASD background; the SD perturbations are governed by the linearized chiral equations. §2.3, Eq. (14), and §4, Eq. (49): the term quadratic in the perturbed SD connection in the Plebański action gives the positive-in to negative-out helicity-flip amplitude (two positive-helicity legs in their all-outgoing convention). §4, Eq. (53) gives its Penrose-transform representation; expansion in ASD momentum eigenstates about Minkowski gives Eq. (68) and the BGK amplitude (76), identified with Eq. (1). The off-shell continuation used for MHV diagram vertices is a separate step, §5, Eqs. (83)–(85).

- **Tim Adamo, Giuseppe Bogna, Lionel Mason and Atul Sharma, “Graviton scattering on self-dual black holes.”** [arXiv:2507.18605v2](https://arxiv.org/abs/2507.18605v2), 29 April 2026; *Class. Quantum Grav.* **43**(5), 055005 (2026), [DOI](https://doi.org/10.1088/1361-6382/ae4a7a). §2.1, Eqs. (2.4)–(2.8): the Euclidean SD Taub–NUT metric is Ricci-flat and Gibbons–Hawking with $V=1+2M/r$ and $dV=\star_3 dA$; its ASD Weyl spinor vanishes ($\Psi_2=0$, $\tilde\Psi_2\ne0$ in Eq. (2.5)). Equations (3.7)–(3.10) in §3.1 give the Hamiltonian deformation of the twistor complex structure, and §3.3.2 constructs on-shell graviton quasi-momentum eigenstates. Equations (4.1)–(4.4) in §4.1 give the background-field functional: the bilinear in two ASD spin-connection perturbations (the negative-helicity legs) is differentiated with respect to the positive-helicity SD deformations. Eqs. (4.20)–(4.24) turn this into a connected tree-level chiral sigma-model correlator on SD Taub–NUT twistor space. The determinant correlator (4.64) yields the background-exact amplitude, §4.3, Eqs. (4.65)–(4.66), with a spin extension in (4.68); see §4.4, Eq. (4.76) and App. C for the three- and two-point cases.

- **Schwarzschild conventions and scope.** In [the manuscript’s curvature calculation](<../paper/main.tex#L126-L131>), $W^-:=E-iB$ denotes the minus combination of the electric and magnetic matrices; the literal Weyl endomorphism on the $+i$ Hodge block is $-(E-iB)$. Neither Weyl half vanishes on the Schwarzschild seed or identically on its tidal branch. The [horizon-regular Toda branch](<../paper/main.tex#L115-L131>) also has zero NUT monopole. Affineness holds for the [off-shell $Q_F$](<../paper/main.tex#L202-L227>), before solving the transverse constraints, not necessarily for the induced response kernel. The pairing encodes the $(p,2)$ tower in the auxiliary interior prescription; distinguish this from a claim that all higher-order finite tails are already matched Wilson coefficients (see the [worldline matching prescription](<../paper/main.tex#L175-L191>) and [degree-five subtraction caveat](<../paper/main.tex#L457-L462>)).

## LaTeX bibliography entries

```latex
\bibitem{Mason:2008jy}
L.~Mason and D.~Skinner,
``Gravity, Twistors and the MHV Formalism,''
\emph{Commun.\ Math.\ Phys.} \textbf{294}, no.~3 (2010) 827--862,
doi:10.1007/s00220-009-0972-4 [\texttt{arXiv:0808.3907v2 [hep-th]}].

\bibitem{Adamo:2025fqt}
T.~Adamo, G.~Bogna, L.~Mason, and A.~Sharma,
``Graviton scattering on self-dual black holes,''
\emph{Class.\ Quantum Grav.} \textbf{43}, no.~5 (2026) 055005,
doi:10.1088/1361-6382/ae4a7a [\texttt{arXiv:2507.18605v2 [hep-th]}].
```
