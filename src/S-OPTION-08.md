# S-OPTION-08. The normal regression remainder pays for a separate Gauss bound

**Optional simplification of T250, not a change of range.** Under its hypotheses the finite argument through \(0<b\le .065\) needs no G170 joint matrix polynomial estimates. In the R247-finite-entry chain one can price the variation of the shape and that of the added normal component entirely separately. The point is to **retain the odd residual R in the affine fit**; it is a strictly helpful term once the support price has contracted. All six substitutions below concern the same unknowns. No subdivision, polynomial chart or dimension restriction is involved in this replacement.

Use R247-finite-entry notation and all its inputs other than G170; in particular \(c=\operatorname{tr}C_0,\ e=c/D,\ \epsilon=b^2D,\ \gamma=\Gamma/\epsilon,\ \lambda=\Lambda/\epsilon,\ t=T/D,\ R/\epsilon=\gamma-\lambda\). Use \(Y=\operatorname{Var}\Psi/\epsilon\) as in (247.4). Here \(G_{\rm ang}=\operatorname{tr}A^4-(\operatorname{tr}A^3)^2/q\) is the scalar Gauss loss, not R247's regression matrix.

## 1. Two decoupled prices

For \(\alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ W=\alpha+x\nu\nu^\top,\ \Psi=sW\), the pointwise identity
\[
 q|\nabla W|^2=K+2G_{\rm ang}+q|\nabla x|^2
\]
follows directly by splitting the ambient derivative into the intrinsic, mixed and normal slots; the mixed slots are the two copies of \(-(A^2-sxA)/s\). By V93 at weight one with the algebraic proof V180, \(EG_{\rm ang}\le .62EK\). Independently
\(q|\nabla x|^2\le 9(\operatorname{tr}\alpha^4-x^2)K\le 9(x^{4/3}-x^2)K\le4K/3\), by projecting \(\alpha^2\) off \(\alpha\) and maximizing the last scalar factor. Thus
\[
 E q|\nabla W|^2\le(1+1.24+4/3)EK\le3.574EK.
\]
Apply the centered test \(\Psi-pE\Psi\) exactly as in R246-affine-center (246.4): the coefficient on \(EK\) is now 2.574. Hence **replace only \(2.611t\) by \(3.574t\) in (247.4)**; the j and other prices are unchanged.

In place of (247.5), retain the trace loss of odd regression in (246.2):
\[
 \epsilon Y\ge\mathcal E\ge c(1-2.03\min(.072,c))+R .
\]
Use \(Y\le Y_+,\ D\le D_+,\lambda\le\lambda_+\), and \(g\) of (247.3). First \(e\le e_1=.065^2Y_+/.85\), since \(1-2.03(.072)>.85\). From (247.3) and nonnegativity,
\[
 R/\epsilon\ge r_1=\max(0,g-(2-g)e_1-\lambda_+),\qquad
 c/\epsilon\le\frac{Y_+-r_1}{1-2.03 D_+ e_1}.
\]
The denominators below are positive. This uses the exact sign \(+R\) in the minimizing derivative fit, not the sign of a freely chosen covariance.

## 2. Scalar substitutions

Retain the order and formulas in R247. Use \(g=.498\) for A, .499 thereafter. The first four numerical columns are inputs, not the simultaneous sharp values of the variables. All other entries are upper bounds except the column marked \(\le r_1\).
\[
\begin{array}{c|rrrr|rrrr|r}
 &D_+&t_+&\lambda_+&\gamma_+&j_+&Y_+&\le r_1& (c/\epsilon)_+&E_0<\\\hline
 A&1&.750&.77&.800&3.60&5.45&0&5.9&-\\
 B&.50&.594&.612&.638&1.75&3.36&0&3.5&-\\
 C&.30&.594&.612&.638&1.41&2.93&0&3.0&.071\\
 D'&.30&.594&.34&.638&1.31&2.25&.142&2.15&.037\\
 E&.18&.565&.30&.580&1.09&1.91&.184&1.75&.0164\\
 F&.10&.542&.27&.535&.92&1.67&.216&1.50&.0081
\end{array}
\]
For arithmetic detail, insert each row in modified (247.4), evaluating at the listed j and Y. The left minus right in the square-root j inequality exceeds .018 for every row, and in the Y inequality respectively exceeds
\(.037,.027,.021,.016,.015,.022\). As in R247 each right-to-left ratio decreases with its own unknown. The last four \(E_0\)'s, obtained from R247 §3 without intermediate rounding and with \(e=.065^2(c/\epsilon)_+\), are below \(.07012,.03662,.01623,.00798\). All these scalar comparisons can be checked by bounding each positive square or cube root upward to the next multiple of \(10^{-9}\) (use downward bounds on left sides).

For clarity, to recover the incoming D values invert (247.3). With the current \(g,e\) and updated upper bound Z for \(\gamma\),
\[
 D\le\frac{(1-g)h}{(g-e)^2+gh},\qquad h=Z-g+(2-g)e.
\]
Use \(Z=.800,.638,.580,.535,.520\) on exiting A,B,D',E,F respectively; the five bounds are below \(.434,.257,.166,.090,.060\). A permits G298 exactly as in R247, so B and C have the listed inputs. C gives \(\lambda<.34\) by (247.6). D' gives \(\gamma<.580,\lambda<.30\); E gives \(\gamma<.535,\lambda<.27\); F gives \(\gamma<.520\). On entering E and F, reuse G298 in the form
\[
 t\le\sqrt{Z/2}(1+.058\sqrt{.594}+.000421(.594))<.565,\ .542
\]
for \(Z=.580,.535\) respectively. This proves all four R247 outputs unchanged. Reset g for T247a as in T250. The other scalar brackets, moment estimates and regularity hypotheses remain as in T250; this replacement removes the G170 joint estimate, not those prerequisites.
