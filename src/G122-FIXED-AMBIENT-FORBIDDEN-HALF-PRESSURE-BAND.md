# G122. Fixed-ambient forbidden normalized pressure band directly from T127

This uses the **already checked** scalar T127 sign and the B053/B054 or T129 extension of T124–126, not the proposed G121 scalar inequality. Write \(c_*=1/\sqrt\pi\). Let an actual fixed-ambient minimizer at half volume have a smooth compact convex essential factor of rank \(n=d+1,\ d\ge78\), oriented by \(H=u-b,\ 0<b\le .06454\). Then
\[
                       b\sqrt d\notin[.438,1.659].                 \tag{122.1}
\]
No claim is made here that an arbitrary fixed minimizer has this orientation and regularity.

Indeed, for T127's original \(h,k,f=.455+.35s\), keep the centered price \(b(Ef)^2/U\) in place of \(.307 b^2\). Write \(\mathcal P\) for actual perimeter. The same two signed normal bounds with coefficients \(c_*\pm.75 b\), AM–GM, and T127 give
\[
 \frac bU(E f)^2-.307 b^2
 +E\sum_i\alpha_i^2\Xi_{\mathrm{T127}}(s,\alpha_i,b)
 \le 4(1-c_*/\mathcal P)\le4(1-c_*/p_*),                          \tag{122.2}
\]
where \(p_*=\rho_n(\operatorname{med}\chi_n)\) by the ball competitor. There is no need for a free line. In fact, with upper-side volume \(m\ge1/2\), (122.2) through its first inequality holds replacing \(c_*\) on the right by \(c_*-1.5b(m-1/2)\), provided T129 applies.

Set \(a=d^{-1/2},\ x=b\sqrt d,\ y=U/\sqrt d\). Since \(s\sqrt d\ge H\) pointwise and \(U\le R\) with \(R-d/R=b\),
\[
 d\,\frac bU(Ef)^2\ge x\frac{(.455+.35(y-ab))^2}{y}
 \ge x\frac{(.455+.35/1.00367)^2}{1.00367}.
\]
Indeed the fraction decreases for \(y\le R/\sqrt d=:r\), as \(.35r<.455-.35ab\); \(r-ab=1/r\), and \(r\le 1+ab/2+(ab)^2/8\). This last number is less than 1.00367.

Here is an elementary perimeter estimate without numerical inversion. Put \(L_d=\log(\rho_{d+1}(\sqrt d)/c_*)\), tending to zero by Stirling. The gamma recurrence with \(z=1/(d+1)\) gives exactly
\[
 L_d-L_{d+2}=1-\frac{1+z}{2z}\log(1+z)+\frac{1-z}{2z}\log(1-z)
 =\sum_{k\ge1}\frac{z^{2k}}{2k(2k+1)}
 \le\frac1{6d(d+2)} .
\]
Thus \(L_d\le1/(12d)\). By the median bound \((\operatorname{med}\chi_n)^2>d+1/3\) (Gaunt–Merkle, arXiv:2002.01884, preceding Theorem 3.1, citing gamma median bounds), monotonicity past the mode gives
\[
 \log(p_*/c_*)\le\frac1{12d}+\frac d2\log(1+1/(3d))-\frac16
 \le\frac1{18d}+\frac1{162d^2}.
\]
Consequently \(4d(1-c_*/p_*)<.22254\). Dropping the nonnegative scalar remainder in (122.2) gives
\[
                x(.455+.35/1.00367)^2/1.00367-.307x^2<.22254,
\]
impossible by concavity on the stated interval (endpoint values \(>.22299,.22278\)). This proves (122.1).

Side consequence for the remaining upper-pressure sector: if \(x\in[1.659,2]\), then \(Es>.94\) from T126 and (122.2) imply
\(y\ge .614656 x/(.22254+.307 x^2)\); combining \(Es\ge y-ab\) in the previous sharper price improves the lower bound if \(y>.94+ab\). Thus any residual at high normalized pressure necessarily has large total normalized support.

**Internal check.** The coordinator verified the exact centered-price transfer, the mode-density telescoping and median inequality, and the endpoint margins. This is an exclusion of a pressure interval for the stated fixed-ambient cores; it neither proves that all optimizers have this convex orientation nor identifies either residual pressure sector.
