# B106. Actual slope control through .00054 from half mass

For the realized dimension-free profile, every supporting pressure satisfies
\[
       0<b<18\Delta \quad (0<\Delta=m-1/2\le .00054).
\]
This is a pressure result, not an exact-profile assertion on the newly enlarged interval. It uses G162's geometric centered Jacobi pairing and extends the width step without any paired maximum-gap assumption. A conditional value transfer is stated separately below.

### Geometry and first aperture

The G152 shifted-anchor test with the same seven/eight reference anchor and first comparison \(r=3,\ g=.067319+3.49t\) has strict contradiction margin \(>1.5868\cdot10^{-6}\) at \(x_0=.00054\); the cleared W coefficients exceed .0004885. Thus \(b<b_*=.06732\) up to and slightly beyond the endpoint.

In T124/124a use \(3b\) as in G162. Now \(X<.153\) and \(v_0(1.30b)/b>1.422,\ -v_0'<.057\) on the contradiction range. The factor \(1.329(1.30)+.75(1.422)+(1-2.722b_*)^2/(2+b_*)\) exceeds 3, while \(16(1.422)/9>2.52>1.30+\sqrt{1.30/(1-b_*/2)}\). Hence the same directional estimates hold. In T129 §4 the quartic at \(b_*\) has two coefficient minima \(>.005289,.001308\); the derivative in b is bounded above by \(.0632u^2+.952u^4-u\le0\) for \(u\le.89\). T129's large-u argument is unchanged. Consequently
\[
 X<9.399 b^2,\quad G<17.80 b^2,\quad
 .075 G\left[2/(1-3b)+X/(1-3b)^2\right]<.01557 .
\]
Use \(1.017\) for the inverse regression coefficient; \(1.017 b_*/(1-4b_*)<.095\).

Keep G162's two slopes \(h',f'\) and \(h(1),f(1),P(1)\); use \(P'=f'^2+(1+.095s)h'^2\). The primitive has \(P(0)>.02350\). The unchanged \(f\) lower supporting line gives \(Ef>.65952\) by the bounds on \(X+G\), and \(b(Ef)^2/U>.217 b^2\) as before. All gradient cancellations are the same as in (162.1).

### Scalar reserves and second pressure bootstrap

With these two changed coefficients in \(\Psi\), the exact comparison values are
\[
 \Psi\ge .10 b^2 \quad (0<b\le .06732),\qquad
 \Psi\ge .35 b^2 \quad (0<b\le .0182).
\]
The companion is an extension of the already checked G162 replay, using the following changes only:

* In the low \(s\le.8\) argument keep \(M=1.076s h^2+P\); \(1.017/(1-.8b_*)<1.076\). The same first G126 case II proof at \(b_*\) passes, with minima above .09685,.20813,.67237,49.66,1822.59. The two low scalar columns are \(>.04119\) and \(>24.35\). As in G162 this proves even .36 \(b_*^2\) in that sector.
* For \(s\ge1.65\), use unchanged T128's Q and test its residual with the additional cuts .75,1.25,1.50,1.75. The eight minima exceed .00099,.1067,.01522,.1420,2.8740,5.8158,66.9535,.00099. Its two scalar columns after subtracting .36 \(b_*^2\) have minima \(>.06813,.02040\) including the final shifted-power row. The same affine-in-angle endpoint argument applies.
* In S98k replace the upper-angle row by \(U_1+t(.000285+.00125z)\), \(b=b_*t\) in both rows. The positive cleared residual has minimum \(>3.4888\cdot10^{-6}\) and the initial margin exceeds .0007279. Check the scalar with the two stated reserves, rescaling t by \(.0182/.06732\) only for the sharper reserve; the overall minima exceed \(3.8175\cdot10^{-7}\) and \(7.2277\cdot10^{-6}\), respectively. The actual supremum endpoint \(x=1\) was retained in the ODE sign.
* In the central low-angle V87 sector keep \(r_0=2.3\), now with \(Z=.06732,.0182\). Use the exact quadratic coefficients given by the companion and .10,.35 in the corresponding constant terms. The same argument applies since \(1-b\alpha s>.97\). The respective minima for \(p^3 A,p^4(4AD_1-B^2)\) exceed \((.9060,.1726),(1.1237,.1829)\); the base D signs also pass.

G162's integrated inequality first gives \(.317 b^2<6b\Delta/c\), hence \(b<33.55\Delta\le.018117<.0182\). Then \(.567b^2<10.636(b\Delta-\Delta^2)\). At \(b/\Delta=18\) the difference between its left and right normalized sides is positive, and increases thereafter. The same remains true using a slightly smaller constant, so right limits give the stated bound for all supporting pressures, including the endpoint. In particular \(b\le.00972<.010\) there.

**Conditional transfer, not yet a theorem of the whole window.** If the absolute-pressure classification from G163 and its remaining scalar work is completed through .010, G150/161 and B090 give the exact prescribed profile and equality cases on \(|m-1/2|\le.00054\) for every \(N\ge125000\). At this \(K\) the R6 winning rank bound \(1/(3\sqrt{K-1})+.37/(K-1)^{3/2}<.000943<\sqrt\pi\, .00054\) controls the round alternative, and all remaining outer witnesses with \(b>.010\) have rank plus one \(<40000\) by R27. Neither this conditional claim nor the proved pressure bound asserts the full all-dimensional value.
