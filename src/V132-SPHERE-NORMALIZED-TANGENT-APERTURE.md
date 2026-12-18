# V132. One curved high-support envelope through pressure .20

Retain R164, V130, B120 and T157b. Let \(E_0=1-y-.118 b^2,\ .15\le b\le.20\). For the hypothetical positive T133 contact with \(y=a/b\ge.79\),
\[
 \boxed{\quad \ell^2=da^2<1-B+E_0(3.455-11y E_0).\quad}
\]
This supplements T157b at upper supports and pressures; use the better bound at any point. In particular it retains the full sphere normalization as \(E_0\downarrow0\). It does not exclude a pressure range.

Indeed copy R164 §§1–2 with the following small modification. Its assumption \(\ell^2\ge1.167\) is no longer needed: \(n a^2\ge1-B+a^2\ge.99\) by trace Cauchy, so use \(\operatorname{tr} C/n\le .2\cdot1.021/.99<.21\) in place of .18. As in T157b use \(a\operatorname{tr} C\le1+.04y(\sqrt{2.07}-y)<1.021\). Thus R164's improved floor \(g=.4931\) and angular variance coefficient 1.113 hold, and the L coefficient in that variance comparison is at most
\[
 \frac{1.052+.34/.17+.4\cdot.21+.21^2/.13+6.21\cdot.155+.448+.448^2/(4\cdot.96\cdot2.75)}{1.9532}<2.53.
\]

In the notation of T157b take \(w=2.4 E_0,\ C_1=(1+gb)^2,\ J=C_1D+e(y-g)[2+b(g+y)]\). Then
\[
 C_1[X+B-\epsilon(1-B)-e(1+b/\omega)E_0-(Db^2-be/\omega)L]
 -J b^2[1.113(X+B-b^2 L)+2.53L]\le0
\]
for \(X=\ell^2-1,\ 0\le L\le1.733 E_0\). As \(W(1)\ge0\) and the B120 comparison is strict, \(E_0>0\). The polynomial is increasing in X. Substitute the proposed upper bound for X and **divide by the common factor** \(E_0\) before bounding the result. Over \(y\in[.79,1], b\in[.15,.20]\) with no cuts, the tensor Bernstein minima of \(J,C_1-1.113 b^2 J\) at bidegrees \((4,7),(4,9)\) exceed 1.5185 and 1.0363. At L equal to zero or \(1.733 E_0\), respectively, the minima after division at bidegree \((6,11)\) exceed \((.00419,.04069)\) for \(\omega=.657\) and \((.04876,.01976)\) for \(\omega=.76\). Use the ordinary coefficient rule in R164 and T157b. Separate affinity in \(L/E_0,1/\omega\) proves strict positivity, a contradiction. The companion V132.py reproduces these signs.