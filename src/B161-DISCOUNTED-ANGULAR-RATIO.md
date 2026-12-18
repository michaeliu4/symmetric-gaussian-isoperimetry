# B161. The discounted angular price through ratio .392

At the actual quarter-pressure T133 contacts of B157/B159, write \(\ell=L/T\) when \(T>0\). Then for \(\ell\le.392\) the G196a discounted option suffices:
\[
 \boxed{\quad .2401\Lambda\le E\,\frac{G}{2q+7H+31.46G/(\mathcal M-z^2)}\quad}
\]
where \(\mathcal M\) is any valid upper bound on \(d a^2\) and the zero-quotient conventions of G196a apply. This extends G196a's .375 ratio cutoff, not a pressure exclusion; scalar availability and one common derivative allocation are separate.

In G196 §1 replace .471 by \(\rho=.4815\) using B159, and use \(\|S\|\le.300/.8169<.368,\ \|M\|\le.451\). The same positive-cubic proof applies since \(\|M-\rho b I\|<4\rho b\), \(\|SP^{-1}\|<1\), where \(P=I-S\) in that proof. Thus \(\rho V_A\le T+(2y-\rho)\mathrm{tr}\,U\).

Set \(p=.246\), \(B_+=p^2\), \(\ell_*=\! .392\), \(r=\sqrt{(T-k_{\rm der})/T}\), \(h=\ell_*+.647r\), \(\gamma=EG/(b^2T)\in[0,.62(1-r^2)]\). Then \(H_*/T\le h\) since \(\sqrt{\ell_*/.9375}<.647\). The same double-center Jacobi comparison as in G196 §2, with Young parameter .125, gives
\[
 j\le \frac{2(1.125)}{2-1.25p}
 [1.611(1-r^2)-2\gamma+.208h]
 +9(.395)^2 r^2/.9375 .
\]
Here \(Eqx/Q\le p\sqrt{2.4/.9339}<.395\), and the centered \(x(x-c)^2\) term gives a coefficient at most \(p(.836)<.208\) in front of \(H_*\). With S98zzl, \(|C|^2\le Q+2.4p^2<1.122\) in the tensor variance calculation. Use Young at .35 to obtain
\[
 V/T\le V_*=\frac{1.35(1+2\gamma+j)+(1+1/.35)(1.122)\ell_*}{2-1.35 B_+},
 \qquad V_A/T\le A_*=\frac{1+(2-\rho)B_+ V_*}{\rho}.
\]
The trace bound \(\mathrm{tr}\,U\le b^2 V\) is the same orthogonal projection as in G196.

Now \(t=\sqrt{1-B}>.9692\), \(d a^2<1.330\). For the discounted denominator \(W'\), the exact upper estimate \(W'|Y|^2\le(2q+7H)|Y|^2+31.46G\) holds by G196a. Using \(Eq|Y|^2\le .9758V_A\) and G196's radial splitting at \(t\) gives
\[
 EW'|Y|^2/T\le C_*=2.032A_*+.699h+31.46B_+\gamma .
\]
Indeed \(1.9516+84[B_+/(1+.9692)]^2<2.032\) and \(8.4B_+(1.330)/.9692<.699\).

If the option fails, V117's signed projection and Young with .31 yield
\[
 (1-B_+\ell_*)^2\le \ell_*(1.31)
       [ .2401 C_*+(B_+/.31) j ].
\]
The surplus is affine in \(\gamma\); the two endpoints give quadratics in r. The BigInt check uses endpoint and interior-vertex minima, respectively above .00337204 and .02514014. This establishes the bound, including the limit of arbitrarily small positive \(T\) with the ratio constraint. There is no sum with the high-ratio angular option.
