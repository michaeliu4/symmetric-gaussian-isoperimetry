# S-OPTION-04. A common geometric centering estimate at six adjacent knots

This optional lemma gives one analytical replacement for the **centering only** in V242 §1, V243 §2, V245 §1, V245a and V247 §1. It gives no sector estimate. It uses the same spare-line premise, reciprocal primitive and exactly one radial credit as S98zzzb §1 and S98zzzc §3. All the conclusions below hold with the original fields and the original debit budgets. The constants do not involve an interval calculation.

## 1. The common bound

Let a smooth compact convex centrally symmetric essential core satisfy the ordinary centered even and spare-line odd tests. Write \(Y\) for position, \(\nu\) for outward normal, \(u=Y\cdot\nu\), \(X=\Pi Y\) **unscaled**, \(H=u-b\), \(a=1/Eu,\ \epsilon=a^2,\ B=b/a,\ p=au\). Take
\[
 D_*=(d+B)\epsilon-1,\quad L=\epsilon(|Y|^2-E|Y|^2),\quad
 r=1+BL/4,\quad \Lambda=1-ab-E|A|^2 .
\]
Suppose
\[
 1\le B\le1.191,\quad 0<b\le.341,\quad
 \epsilon\le .11083,\quad 0<D_*\le.24,\quad
 \Lambda\le .54 b^2D_* .
\]
Use \(\alpha=.85,\ 0\le\beta\le .17\). Then for the fields \(\phi=(r^{-2}-p^{-2})/(2\epsilon)\), \(\ell=L/\epsilon\), the combined centering debit, net of the one radial credit, is at most
\[
                     \boxed{\ .0632\,D_* B^4\,EL^2\ } .                 \tag{1}
\]
There is no restriction on the taper or signed drift other than the integration-by-parts hypotheses giving that same radial credit.

Put
\[
 S=D_*/\epsilon,\quad F=(p-1)/\epsilon,\quad v=EF^2/S,\quad
 K=E\ell^2/S,\quad \xi=EF\ell/S .
\]
Here K denotes a normalized scalar moment, not the regression matrix. The positive drift \(\mathscr L=-\Delta+X\cdot\nabla\) satisfies
\(\mathscr L\ell=2(\ell-B\epsilon F),\ \mathscr Lp=(q-1)p+B\epsilon,\ q=|A|^2\).
Ordinary stability at \(p-1\) gives \(2E(p-1)^2\le\Lambda\), hence \(v\le.27 B^2\). Pairing the first identity with p and using \(\nabla p=a A X\) gives \(\xi\ge0\); pairing it with \(\ell\) gives \(K=2(1-\epsilon v)+B\epsilon\xi\), since \(E|X|^2=S(1-\epsilon v)\). Thus
\[
 1.93<2-\Lambda/D_*\le K\le 2/(1-b^2/8)<2.030,\qquad
 \xi-v\le K/4 ,
\]
by \(\xi\le\sqrt{Kv}\).

For a scalar f equal to \(\phi\) or \(\ell\) put \(c_j(f)=E(p^jf)/D_*\), \(j=1,2\). Subtract \((Epf)p\) from \(pf\) before the ordinary test. Since \((\mathscr L-1-q)p=B\epsilon-2p,\ Ep=1,\ Ep^2\ge1\), its integrated centering debit, in units \(2\epsilon^3S^2\) after the common factor \(\epsilon\), is at most
\[
 2c_1c_2-c_1^2 .
\]
For \(f=\ell\), \(c_1=\xi\). The spare-line test on the components of \(pY\) gives \(2Ep X\cdot\nabla p\le B\epsilon Ep |X|^2\) since \((\mathscr L-q)(pY)=B\epsilon X-2\nabla p\). Hence
\[
 E p^2\ell=B\epsilon E p^2 F+2E p X\cdot\nabla p
 \le B E[p(D_*+L+1-p)]=B D_* [1+\epsilon(\xi-v)] .
\]
Deduct the S98zzzb radial credit \(B\xi\) **once** in these units, before multiplying by \(\beta\). This bounds the radial cost by \(1.113 B\xi-\xi^2\), since \(1+\epsilon K/2<1.113\).

## 2. The support–radius mismatch

For \(f=\phi\) put \(Z=F-B\ell/4\), so \(\epsilon Z=p-r,\ EZ=0\). Completing the single square gives
\[
 c_2=\frac{E[Z^2/r^2-(B/2)\ell Z/r]}{2S}\ge-B^2 K/32 .
\]
Expanding \(1/r+1/(2r^2)\) around 1 gives the exact identity
\[
 \frac{c_1+c_2}{2}=\frac{1}{2S\epsilon^2}
 E\left[\frac{p-1}{2pr^2}(p-r)^2+
            (p/r-1)(3+1/r)(r-1)^2\right]
       +\frac{3}{32}B^2K-\frac38 B\xi .                               \tag{2}
\]
The key point is to bound the two mismatch terms **on the same ray** through \(p=r=1\). We claim their sum is at most
\[
               .108(p-1)_+^2+.520(r-1)^2 .                            \tag{3}
\]
In fact \(p^2\le1.24+L\), so \(r>.630\) and \(p^2/r^2\le4/(4-1.24)\) by maximizing with \(r\ge 1+L/4\) for \(L\ge0\) and using the increasing bound from \(r\ge1+1.191L/4\) on \(L<0\). Consequently \(m_1=(p-1)/(2pr^2)\le (2/27)4/(4-1.24)<.108\). If \(p\le r\) this proves (3) directly: the first term is either nonpositive or bounded by \(.108(r-1)^2\). The case \(r=1\) is immediate.

For \(p>r,\ r\ne1\), put \(d_0=p/r-1>0,\ q_0=1-1/r,\ w=(p-1)/(r-1)=1+d_0/q_0\). The left side after subtracting \(.108(p-1)_+^2\) and dividing by \((r-1)^2\) is
\[
                  m_1(w-1)^2+d_0(4-q_0)-.108\frac{(p-1)_+^2}{(r-1)^2}.
\]
* Above 1, i.e. \(r>1\), this is bounded by
\[
 -.108+d_0(4-q_0-.216/q_0)
 \le-.108+.204(4-2\sqrt{.216})<.520 .
\]
* If \(r<p\le1\), then \(d_0<.078\) by using the intersection of \(p\le1\) and \(p^2\le1.24+4(r-1)/1.191\) in the ratio \(p/r\). Thus the expression is at most \(.078(3+1/.630)<.520\).
* If \(r<1<p\), then \(2(p-1)+3.35(1-r)\le.24\) gives \(d_0\le.12\) and \(-q_0<.078\). For \(z=-w>0\) one has
\[
 m_1(w-1)^2=\frac{d_0(1-q_0)^2}{2(1+d_0)}z(1+z)\le.0623 z(1+z).
\]
The expression is therefore at most \(.12(4.078)+.0623^2/[4(.108-.0623)]<.520\).

This proves (3), with no chart or polynomial tests.

## 3. One scalar optimization

By (2)–(3) and \(v/B^2\le .27\), the mean is bounded by
\[
 (c_1+c_2)/2\le B^2(J-.375t),\qquad J=.110K+.01458,\quad t=\xi/B\ge0 .
\]
If \(c_2\le0\) use \(2c_1c_2-c_1^2\le c_2^2\); if \(c_2>0\) and the charge is positive then both means are positive and
\(3(2c_1c_2-c_1^2)=(c_1+c_2)^2-(2c_1-c_2)^2\).
Consequently the total cost, in units \(2\epsilon^3S^2B^4\), is bounded by
\[
 .85\max\{(K/32)^2,(J-.375t)_+^2/.75\}+.17(1.113t-t^2)_+ .
\]
The first branch, with the entire radial term, costs at most .05607, less than \(.85J^2/.75\) already at \(K=1.93\). The second decreases up to the cutoff \(J/.375\), by \(.85J>.17(1.113)\) and \(.85(.375)^2/.75<.17\); beyond the cutoff use the first. Since \(J^2/K\) increases on this range,
\[
 \frac{2(.85)}{.75}\,\frac{J^2}{K}\le
 \frac{2(.85)}{.75}\frac{(.110(2.030)+.01458)^2}{2.030}<.0632 ,
\]
which proves (1).

## 4. The four budgets

Use \(1+D_*=(d+B)(b/B)^2\), so that
\[
       D_*B^4=\frac{D_*}{(1+D_*)^2}\,[(d+B)b^2]^2 .
\]
Both factors increase in the displayed positive variables in our range. Thus no pressure split is needed. Here are upper bounds on the ratio of the net centering charge to \(EL^2\):
\[
\begin{array}{c|r|r|r|r|r}
 k & d\le & b\le &D_*\le &\text{cost below}&\text{allowed}\\\hline
9&11&.34098&.235&.01957&.021\\
10&12&.32285&.217&.01751&.021\\
11&13&.30731&.195&.01551&.018\\
12&14&.29381&.179&.01400&.018\\
13&15&.28194&.169&.01295&.014\\
14&16&.27140&.158&.01194&.013
\end{array}
\]
Use \(B\le1.191\) even in this last table. The geometric hypotheses, including \(\Lambda/(b^2D_*)\), come respectively from R333, T236, G280/T235 and G273/V241 at their declared ranks, with R216 endpoints. At the **separate** \(k=11,12,\ d=k+3\) low-excess application V245a, assume its stated inputs; \(D_*B^4\le .140(1.15)^4<.245\) gives a cost below .01549, still within .018. These comparisons do not assert these hypotheses for any further ranks or for fixed-dimensional ordinary stability alone.