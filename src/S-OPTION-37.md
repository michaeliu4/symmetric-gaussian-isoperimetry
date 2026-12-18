# S-OPTION-37. One normal-law argument for both reciprocal columns

**Optional central specialization of Rank R277-free-normal, not a new pressure bound.** This replaces T271c **in G313b** when using the R277 outer proof. It gives the price with \(R\), not the stronger one with \(r\). Keep the G313b comparison, including G311; G315–316 provide a different option. As in G313b assume the geometric output of R272 and T270, \(.22\le b\le.25,\ D\le.0676,\ R\le.072\); use \(k\le.32\) from R274a and G312 (312.4). These only require the A price of R277 with R. We claim for **either** \(H=G^\top G\) **or** \(H=(\operatorname{Sym}G)^2\),
\[
 \frac{H:\Delta}{bD\sqrt D}<.0114+.0334R+.00508\sqrt D .
\]

The observation is to **symmetrize the free column as well as the test**. Write \(J=NF^{-1},\ G=J-aI,\ V_0=\operatorname{Sym}G,\ K_s=G-V_0\). In R277 §1 take the free column \(J_d=J\) in the first case or \(J_d=aI+V_0\) in the second. In both cases \(T=\operatorname{Sym}(H J_d)\succeq0\): the second case is just polynomial calculus. Both (277.1) and (277.2) hold with this column. To charge \(Ef=\mathrm{tr}(TN)\) by the **same** law \(\mu\) as R277 §3 it suffices to note
\[
 E\nu^\top V_0(aI+V_0)V_0\nu-\mu(x^2(x-a)^2)
   =2\mathrm{tr}(K_s^\top K_s G N)+
     \mathrm{tr}(K_s^\top(aI+V_0)K_s N).
\]
Indeed in the difference expand \(V_0\nu=G\nu-K_s\nu\) and use symmetry of \(G^2N\) and \(GN\). Thus the cost of symmetrizing is quadratic rather than linear in the skew part.

### Central row

Use R277's notation, \(z=\sqrt D,\ t_*=1.016,\ B=.25,\ g=.49,\ e=.020,\ \beta=2.07,\ y_*=.882,\ \gamma_*=.562,\ h=.080,\ \rho=.330,\ K=1.030,\ m=.139,\ l=.086\). The top translation in G313b precedes the reciprocal estimate; it gives h and K, and \(b\|F^{-1}\|\le\beta\) follows from R27. The following are substitutions in R277 §§2–4:

* \(\|N\|<.112,\ \mathrm{diam}\,U\le.208,\ \|[S,U]\|_1\le.110 c,\ \|L-U\|\le.087c,\ \|L-U\|_1\le.112c\). For the first commutator use \(t_*^{3/2}K(.208)/2<.110\). Thus \(|K_s|\le.048D,\ \|J_d-U\|_1\le.168D,\ \|G\|\le.1275+.168D<.139\); in particular \(aI+V_0\succ0\). Also \(\mathrm{tr}(K_s EA K_s^\top)/(bD)\le.048^2t_*\rho D/.22<.00352D\). By V272 (272.3),
\[
 E|(U-aI)\nu|^2/\epsilon
 \ge g^2(1-e)-.125(.255)(.110 e)^2(.0676)/.22^2>.235.
\]
These are the auxiliary prices used by G313b.
* \(\mathcal E\le(k+\gamma-\lambda)\epsilon,\ |V|^2\le .471\) for \(V=U-.35aI\), and \(\Psi-Q+.70ab\delta\le\Lambda-2.34v\) (unrounded \(2.3483\ldots\)). In the normal residual use
\[
 \frac{\|(J_d-U)\nu\|_2}{D}\le
 e[\sqrt{K+\beta^2(.32)(.0676)}+.087\sqrt{.112}]
       +.048\sqrt{.112}<.03784.
\]
So \(E|(J_d-U)\nu|^2\le.030D\epsilon\). Use 1.445 instead of 1.47 in (277.2), since \(v\le.155(.0676)/16\).
* In §3 the right endpoint correction gives \(h+Ke(.0676)/(.22y_*+h)<.08509<l\). Use \(n_2=-.008\): \(m^2+Ke(.0676)-.0484[g^2+2g(y_*-g)]<-.0095\). For the normal chord use \(w=.336\). Its R slope is at most .04158. Its constant before the skew correction is at most
\[
 (gB)^3+e[(w+gB)n_2+1.51wgB^2]
\]
**only when the bracket is positive at the chosen b**; otherwise drop that bracket, giving the still smaller bound \((gB)^3\). For the maximum substitute \(B\) since the bracket increases on \([.22,.25]\). Thus, allowing for the above skew difference at most \((.25+3m)(.112)(.048)^2D\) after division by D, take \(I_3=.00210+.0416R\).
* For the last covariance the replacement of \(J_d\) by U costs \((\rho-.35(.22)y_*)(.03784)z<.0100z\) after normalization. Use the same chord and root tangent as R277 for coefficients .043193 and .22654 or less, giving an upper price \(.0433+.227R+.0100z\).
* In §4 \(A_*<.02156,\ |G|^2/D\le1.044,\ |H|^2/D\le.017+.00036D\) (the constant before rounding is below .01694). For the symmetric case use \(\|\operatorname{Sym}G\|_{S_4}\le\|G\|_{S_4}\) by the triangle inequality for the fourth Schatten norm.

Finally in R277 §5 take \(k_* = .693+.022R-3.254v_0+.072D+.076z\) by G312. The coefficient of \(v_0\) remains positive since \(.017/.112-.028(2.34+3.254-.471)>.008\). Use \(v_0=.155,\sqrt{v_0}<.394\) to get
\[
\begin{split}
 \frac{H:\Delta}{bDz} \le{}&
 .25\big[.028(.562+k_*+.030D+(.471-2.34)(.155))
                 +.155(.017+.00036D)/.112\big]\\
 &+.394[1.445 I_3+.056(.0433+.227R+.0100z)]\\
 &+.25(.155)[.139^2(.168)+.35(.25)(1.044)]z\\
 <{}&.011260+.02885R+.004420z+.000839D .
\end{split}
\]
This implies the claimed central price by \(z\le.26\). Only the positive R-weighted price is asserted, not a change of the lower or upper comparison elsewhere.