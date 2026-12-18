# B066. Relative Hardy prices for low normalized support

Let a smooth compact centrally symmetric convex essential Gaussian stationary core satisfy \(H=u-b,\ b>0\) and ordinary even volume stability. Write \(U=Eu,\ h=u/U>0,\ q=|A|^2,\ s=\sqrt q,\ B=b/U,\ X=1-Eq,\ \Lambda=X-B\). Set \(\mathcal R=E(s+1)(s-1)^2\). Then, for \(Y=h^{-1}, m=EY\),
\[
 E[(1+2q)(Y-1)^2]+6(m^2Eh^2-1)+3B(m^2-1)+B(EY^3-1)
                  \ \le\ 4\Lambda+18\mathcal R .
\]
All prices on the left are nonnegative. With \(Y=h^{-2}\) one also has
\[
 E[(1+9q)(Y-1)^2]/10+\tfrac45B(Eh^{-5}-1)
                   \ \le\ \tfrac95\Lambda+33.3\mathcal R .
\]
These are integrated relative bounds; no pointwise support or curvature estimate is inferred.

Indeed \(Lh=2h-B\) and \(\mathscr D h=(1-q)h-B\) imply \(E[(1-q)h]=B\). For \(Y=h^{-\rho}\) and \(\beta=\rho^2/(2\rho+1)\), integrate its gradient energy using \(G=\beta(1-h^{-2\rho-1})\), \(G'=(Y')^2\). The exact identity for \(Q_c(Y)=Q(Y-(EY)h)\) gives
\[
 2E(Y-mh)^2+Bm^2+\beta B E h^{-2\rho-1}
                         \le(1+\beta)E[(1-q)Y^2].
\]
At \(\rho=1\), \(E(Y-mh)^2=E(Y-1)^2+m^2Eh^2-1\); at \(\rho=2\), \(E(Yh)\le\sqrt m\) and the corresponding difference is at least \(m^2-2m^{3/2}+2m-1\ge0\). Expand \(Y^2=(Y-1)^2+2(Y-1)+1\). After moving its first term to the left the multiplier is \(1-\beta+(1+\beta)q\). Complete the square against \(2(1+\beta)(1-q)(Y-1)\) using half this multiplier. Finally \((q-1)^2=\mathcal R_{\rm pt}(s+1)\) where \(\mathcal R_{\rm pt}=(s+1)(s-1)^2\). The elementary ratios \((s+1)/(1+2q)\le9/8\) and \((s+1)/(1+9q)\le37/36\) give the advertised prices.

## Exact localized version

With \(c\ge2^\rho\), let \(f=(h^{-\rho}-c)_+\) and \(m_f=Ef\). Then
\[
 E[(1-\beta+(1+\beta)q)f^2]+\rho B c^{1+1/\rho}Ef
                       \le \rho c\,E[(1-q)_+ f].
\]
In particular the last expression on subtraction of the linear pressure term is bounded by \(\rho c E[(1-q-Bc^{1/\rho})_+ f]\). To check this, take \(G'=f'^2\), with \(G=\beta(c^{2+1/\rho}-h^{-2\rho-1})\) below \(h=c^{-1/\rho}\) and 0 above. In \(Q_c(f)\), \(E(fh)\le c^{-1/\rho}m_f\) shows \(E(f-m_f h)^2\ge E f^2\). On the active set the quantity \(h^{-2\rho}-c^{2+1/\rho}h-f^2\) lies in \([0,c(2+1/\rho)f]\) using convexity of \((1+y)^{-1/\rho}\). The pressure term satisfies \(h^{-2\rho-1}-c^{2+1/\rho}\ge (2+1/\rho)c^{1+1/\rho}f\). Move the exact \(f^2\) term before replacing the *remainder* by \((1-q)_+\); this handles negative \(1-q\). The identity is valid by Lipschitz approximation in the compact positive-support case.

At a T133 knot the geometry \(x= \sum(\kappa_i/s)^3\) obeys \(xH\ge s\) by Cauchy and \(bU\le2\). Thus low h forces \(x\ge s/(Uh)\ge bs/(2h)\). This makes the cutoff a possible transfer to the inactive nodal reserve T139. The latter already implies \(1-\overline Z(x)\ge(x\sigma_x-b)_+^2/16\): its upper active angle is \(a=1/\sqrt{k-1}\), \(a\sigma_a=1/R_k(b)<b\) since \(b>1/\sqrt{k}\), and \(\xi'(x)\le1\) for \(\xi=x\sigma_x\). The actual high-angle integrated comparison is not proved by either bound alone. Compare G138 for a separate localized geometric use.
