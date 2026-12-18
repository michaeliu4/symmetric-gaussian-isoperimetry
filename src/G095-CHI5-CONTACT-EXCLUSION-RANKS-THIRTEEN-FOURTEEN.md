# G095. Rank-five contact exclusions in ranks thirteen and fourteen

Geometry G91. Scope: conditional on the [rank-five contact aperture G091](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md), whose right-endpoint hypothesis is now supplied by [S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md). The angular flux is from R101a and the corresponding V069 projection proof, before paying for the support variance. The code and all twenty data rows are in the [exact rational replay](G095-chi5-ranks-13-14-replay.py); the coordinator reran the exact script independently, matching all numeric outputs in the checked [log](G095-chi5-ranks-13-14-replay.out), ignoring only a trailing blank line. Conditional high-rank eliminations do not complete the rank-five arc. Geometry's G87–91 nomenclature within the following proof is author-local (repository G091–G095).

## G91. Rank-five arc: the R101a gradient gauge in ranks 13 and 14

**Conclusion:** within G87, and with the same restrictions for nonround lower-knot winners, ranks 13–14 are impossible. Together with G88–90 this leaves only 6–12. This is a restricted sharp contact test, not classification of all minimizers. The geometric idea from Rank and Variations is to use a compensating flux on the angular sphere when estimating the traceless quadratic component of the mass function, before paying for that component with the support-variance estimate.

Use V69 §§1–3 verbatim, with the following explicit changes. Throughout, take \(n=13,14,\ d=n-1\), and \(m\in[\tau_{56},\tau_{45}],\ P=j_5(m),\ b\le b_5(m)\), with the corresponding G87 lower bounds on b. Set
\[
 \omega=m-.58908949,\quad W=F_n(r)-.58908949,\quad
 p_0=.54352304,\quad p_\omega=p_0-.46360\omega-1.5\omega^2 .
\]
Then \(P\le p_\omega,\ \max(0,.29(b_0-.46361))\le\omega\le.01150\), by G87: \(j_5(.58908949)\in(.543523035,.543523036),\ .46360<b_5(.58908949)<.46361\) by the same recurrence, and \(3<-j_5''=(1+4/r_5^2)/j_5<3.4\). Replace all appearances of .537976 in V69 by \(p_0\). Use \(1.5\le\theta\le4\) rather than equality; the joint test at fixed b is concave in \(\omega\) since its quadratic coefficient is \(u(1.5-\theta)\). Consequently corner testing in V69 still suffices. We retain arbitrary sign of the term \(b-\delta_p\) multiplying \(u(W-\omega)\), which has zero expectation after division by L. The common value for the cubic majorization \(J_3\) is now \(z=3.4\); \(\mu=.35,\ \zeta=.4\) are unchanged. The spectral upper and lower tests and matrix trace price are those in G90, including row-dependent \((U_c,U_*,D_0)\), with \(U_c=3.5,3.6\) respectively and \(e=.2285,.221\) respectively in V69's angular f. Use R103 upper radii 18.3, 19.1 respectively. Split each closed pressure interval at the displayed successive boundaries:
   
    rank 13   .4016 .41 .42 .43 .44 .45 .46 .47 .48 .49 .502
    rank 14   .3979 .41 .42 .43 .44 .45 .46 .47 .48 .49 .502

Use R104's h at the upper pressure and R105's \(C_*\) from the lower pressure. V69's support terms need no other changes: in particular the simultaneous angular divergence and \(2n\Psi\) gauge preserves cubic dependence of the majorant on u and concavity in b. In G91.py, ROWS has G90's structure with the angular vector replaced by V69's 21 entries in the same order; the last tuple contains G90's three spectral scalars and six knots. The three angular vectors used are shared over the entire rank-13 interval, the first three rank-14 rows, and the remaining seven rank-14 rows, respectively. The scaled 54 entries have moduli \(\le4\); the two independent multipliers after k are zero.

The exact scalar calculation uses the same degree-16 test as G90 and the same radial and angular tests as V69, except taking G88's degree-32 Taylor polynomials through centers \(y=13\), zero from \(y=14\) onwards. Here \(|s|<2.54,\ |s'|<1.05,\ |rs'|<2.13\), and V69's notation gives by direct substitution
\[
 |\phi|<6,\quad |r\phi'|<30,\quad |\Psi|<.10,\quad |\Psi'|<.12,\quad
 |\psi|<.009,\quad |\psi'|<.010,\quad |a|<1500,\quad |c|<5,\quad J_3<5100 .
\]
In particular, \(|L|<3,\ |1-F_n|<1.01\) even along the tiny Taylor perturbations. The L and \(1-F_n\) derivatives of the two V69 quantities \(a,c\) are bounded in modulus by \(1,.01\) respectively; the v field and its first two derivatives have moduli below 4000. Thus the derivative of the entire corner expression in either Taylor variable has modulus below \(10^9\); the \(10^{-17}\) data errors are covered by the \(10^{-6}\) subtraction. The degrees after clearing by \(r^3(r+4)^{14}\) are as in V69. The rational signs are an appreciable auxiliary certificate, not a computation-free general theorem.

The exact replay gives spectral coefficient minima \(>1.94\cdot10^{-6}\), C feasibility margin \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized degree-four coefficients \(>1.003\cdot10^{-5}\) after at most seven halvings, on all twenty rows (geometry-G91.py, .out). Replay was performed in two batches with identical checker; the output is arranged in ROWS order with all price checks first. The first, potentially negative, entry of each bracket is the minimum for the unrestricted field \(\eta_r\), not for \(v\).
