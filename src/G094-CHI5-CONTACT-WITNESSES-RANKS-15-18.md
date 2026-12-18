# G094. Prospectively exclude effective ranks 15–18 on the rank-five arc

Geometry G90, under [G091](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md), [R103–104](R103-104-CHI5-NECESSARY-APERTURE.md) and the coupled price in [V067](V067-CHI4-COMPLETE-RANK-TEN-CONTACT-EXCLUSION.md). Geometry's original exact replay passed all 26 rows; no new coordinator cold audit is yet counted here. [Replay](G094-chi5-ranks-15-18-replay.py) · [Output](G094-chi5-ranks-15-18-replay.out).

## G90. The support-variance credit on the rank-five arc: ranks 15–18

Within the conditional G87 contact comparison, with the analogous lower-knot aperture on nonround winners, **ranks 15–18 are impossible**. Combining with G88–89 leaves 6–14. This does not identify the entire fifth branch. We use the V67 support-variance correction, before taking a mean or losing the projected trace term. This costs a second, one-variable polynomial inequality. No gradient gauge of R101a is needed here.

Use \(\zeta=.4\), and V67's (67.1)–(67.2) for arbitrary n with \(\eta=(U_c-\zeta)/n,\ \Lambda=\theta\lambda\alpha^2\, .54352304(n+4)/(4n)\). In other words the raw bound on the shifted tensor costs \(A+B(U-U_c)+C(D-.4)\) for \(D=(1-Eq)/b\), with \(-\Lambda b_1 U_*^2/(2n)\le C\le0\). After removing its trace, the cost is bounded by \(E\mathcal B(u)\) with
\[
 \mathcal B(u)=A+B(u-U_c)+C[2/U_c-u/U_c^2+2(u-U_c)^2/(b_1U_*^2)-.4].
\]
This follows exactly by V67's absorption of the lost mean square with \(2\operatorname{Var}(u)\le U(U-b-U Eq)\). Thus in G89's corrected expression replace the entire term \(-L\Lambda A_*\) by \(-L\mathcal B(u)\). This polynomial costs no extra degree in u or b. The \(\mu\) used for the angular function f is unrelated to \(\eta\), as in G86.

Take the following pressure subdivisions (each adjacent pair is one closed cell); the corresponding R103 radius bounds are 22.2, 21.5, 20.7, 19.9.

    18   .3863 .40 .42 .44 .4589
    17   .3888 .40 .42 .44 .46 .4715
    16   .3915 .41 .42 .43 .44 .45 .46 .48 .4851
    15   .3945 .41 .42 .43 .44 .45 .46 .47 .48 .50

Use R104 at the first tabulated upper pressure at least \(b_1\). Each \(C_*\) is R105's at \(b_0\): this upper bound on \(3-Eq\) uses only the lower pressure via R71, even when the new strip extends past the old upper pressure. The replay's ROWS literal gives \(n,b_0,b_1,h,\mu,C_*,\zeta,\lambda\), the G86 angular vector, the V67 54 integers in units \(10^{-14}\), and the tuple \((U_c,U_*,D_0,a,x_1,x_2,y_1,y_2,b')\). The six spectral knots after \(D_0\) are the V67 ones. Each row satisfies \(U_*^2\ge n-1+b_1 U_*\) and \(0<D_0\le 1/U_*\), so \(U\le U_*\), \(D\ge D_0\). Check (67.2) exactly as in V67, with \(D_0\) replacing .30; allow \(a=x_1\), which does not affect coverage. Insert all interior multiples of .01 in \([.15,2.29]\) in those subintervals. The resulting degree-16 coefficients after multiplying by \(z(1+z^2-b_1z)^2\) exceed \(1.9\cdot10^{-6}\), and the margin \(C+\Lambda b_1 U_*^2/(2n)\) exceeds \(9\cdot10^{-9}\).

For the remaining replay use G89 verbatim with this new price; \(z_{\rm trace}=w=0\). The scaled integer magnitudes are below 3, \(.10<\theta<2,\ 9<\lambda<11\), and the same angular bounds as G89 hold except \(|\delta_0|<.04\). The smaller lower support \(1.706\) still gives \(|s|<3,\ |s'|<1.1\) and the same \(10^{-6}\) approximation allowance by substitution. The degree-96 and degree-four downward checks give \(B_i(Jv)>.000018 B_i(J)\) and final angular coefficients above \(10^{-5}\) to depth at most seven (G094-chi5-ranks-15-18-replay.py and .out). This is a scalar rational certificate for this aperture, not a computation-free general argument.
