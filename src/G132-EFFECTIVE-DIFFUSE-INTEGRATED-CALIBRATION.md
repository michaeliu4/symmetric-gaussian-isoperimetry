# G132. An effective diffuse pressure neighborhood, II: integration without small-o notation

**Claim.** Take G131's hypotheses on b and C and the discrete nodes. Suppose a smooth compact centrally symmetric convex essential core of rank \(d+1\ge3\) has \(H=u-b\), ordinary even volume stability, \(P_{\rm Gauss}\ge 2c(1-\gamma(K_{\rm body}))\), and the G130 geometric inputs (in particular T124–126, T129 §4, V88 and R27). Use G131's notation at \(s=|A|,\ a_i=\kappa_i/s\), and let E be normalized Gaussian surface expectation. Then
\[
                            E Y\le1
\]
with strict inequality unless the core is a sphere at a node of equality in (131.1). There is no implicit sufficiently-small threshold or rank subsequence in this claim. It is intended to be applied only with the specified geometric inputs.

For clarity put \(q=s^2,\ U=Eu,\ Q=E q,\ X=1-Q,\ \Lambda=X-b/U,\ K=|\nabla A|^2-|\nabla s|^2\), and
\[
              R=E[D+W+K+K/s]+E[G;\mathcal A].
\]
On the compact smooth boundary \(s>0\) by the T124 strong minimum argument. All expectations are finite; bounds absorb integrals and need not assert uniform control of the supremum of curvature. We may use Lipschitz tests by smooth approximation and the a.e. zero-gradient rule at corners.

## 1. Dilation price and clipped means

Use G130 with \(\ell=10^{-34}\), \(\bar x=\min(x,\ell)\), \(m=E(s\bar x)/E s\), \(r=S(m)\), \(t=mr\), and \(\mathcal A\) now as in G131. Exactly as there,
\[
 \begin{split}
 &m\le34b,\qquad E(s-1)^2(s+1)\le20 b^2,\qquad X\le 9.6 b^2,\\
 &Z_*=E q(\bar x-m)^2\le 5\ell^{4/3} E K+3b\ell^2 E D,\qquad
 \Lambda\le2.003 E[G;\mathcal A]+10^{-12} R.                      \tag{132.1}
 \end{split}
\]
Indeed the centered ground-state estimate gives
\((2-2b) Z_*\le9\ell^{4/3} E K+4b\ell^2 E D\).
Use V88's interpolation with the same \(\eta=.001\) as G130; nothing requires \(\eta=\ell\). The central cost is at most \(2.0021 E[G+q(sx-t)^2;\mathcal A]\), and the second term inside is bounded in mean by \(1.124 Z_*+12m^2 ED\). Outside the central band use the other denominator, paying at most \(1001 b\) times the integral of \(s^3x+2312bs\). That integrand is at most \(10^{14}D\) on \(|s-1|>10^{-6}\) and \(10^{35}W\) otherwise on \(\mathcal A^c\). These inequalities follow from \(s/|s-1|\le 1+10^6\) in the first case and \(x>\ell\) in the second. The error is much less than \(10^{-12}R\).

## 2. Recenter the angularly varying radial target

Write \(g=f^2\) as in G131. We show
\[
 E[(q-1)f^2]+\frac bU(Ef)^2
 \ge E[(q-S(x)^2)(g(s)-g(S(x)))]-\Lambda(E f)^2-10^{-12}R.        \tag{132.2}
\]
Details are given because a fixed absolute error, even of very high order in b, would not suffice at a contact.

First, with \(A_0=E(1+s)(x-m)^2\) and \(A_1=E(1+s)(s-r)^2\), we have
\[
        A_0\le100 R,\qquad A_1\le10 R,\qquad A_1\le60 b^2 .
\]
For \(s<1/2\) or \(s>2\) use \(1+s\le5D\); otherwise \(1+s\le 6s^2\), and \((x-m)^2\le2(\bar x-m)^2+2W\). Then use \(|S(x)-r|\le b|x-m|/2\) and the first line of (132.1). From V91's splines, \(0\le f\), \(\operatorname{Lip}(f)\le1,\ f(s)\le1+s\); in particular \(|g(s)-g(r)|\le 4(1+s)|s-r|\) and \(E f\le .607+\sqrt{20} b<.608\). Replacing both occurrences of \(S(x)\) in the right expectation of (132.2) by r costs at most \(10^4 b R\) by Cauchy: \(|S(x)^2-r^2|\le b|x-m|\), \(|g(S(x))-g(r)|\le 4b|x-m|\), and \(|q-r^2|\le(1+s)|s-r|\).

The Simons drift \(\mathscr D s=-s\delta+K/s,\ \delta=q-r^2+b(sx-rm)\) gives
\[
 (E s)|Q-r^2|
  \le E K/s+|\operatorname{Cov}(s,q)|+b E s|sx-rm|
  \le 100 R+50b\sqrt R .
\]
For the covariance subtract \(r,r^2\) from the two variables, bounding the product of absolute expectations by \(\sqrt2 A_1\). For the last term use \(s|sx-rm|\le s|s-r|+s|x-m|\) and \(E s\le1\). Since \(E s>.99\) and \(E|g(s)-g(r)|\le60\min(b,\sqrt R)\), it follows that replacing \(q-r^2\) by \(q-Q\) in the expectation with constant r costs at most \(10^5 b R\). Finally the left side of (132.2) is exactly
\[
        \operatorname{Cov}(q,g)-X\operatorname{Var} f-\Lambda(Ef)^2,
\]
and \(\operatorname{Var}f\le A_1\). This proves (132.2).

## 3. Integrated price of the shifted multiplier

We use V94's variational inequalities, spelled out here to fix the signs. Put \(S_1=\delta[h^2/d_b(sx)+sP]\), with P the G131 multiplier, **not** Gaussian perimeter. Then
\[
 E S_1 \ \ge\
 E[(q-1)f^2]+\frac bU(E f)^2+
 E\left[(P/s)K+p'(x)\langle\nabla x,\nabla s\rangle\right]
 -10^{-12} R .                                                     \tag{132.3}
\]

Indeed the T125–126 regression with clipping at 4 and additive error gives
\[
 E(1-q)h^2 \le
 E[h'^2|\nabla s|^2/d_b(s)]
 +b E h^2 q\sum_i a_i^2\rho(\kappa_i)
 +b^2\|\mathscr R\|_F^2 E s(s-4)_+ ,
 \qquad \rho(z)=z/d_b(z),
\]
where \(\mathscr R=(E q h\nu\nu^\top)(EA-bEA^2)^{-1}\). For this last term the trace cost \(\operatorname{tr}[\mathscr R(EA-bEA^2)\mathscr R^\top]\le 3 E q h^2/(1-3b)\) is \(<13\) by T124a's Schur inequality, and \(EA-bEA^2\succeq .49 b I\). Thus \(b^2\|\mathscr R\|_F^2\le27b\). Everywhere \(h^2\le4\). On \(s\le2\) replace \(\sum a_i^2\rho(\kappa_i)\) by \(\rho(sx)\), with upper error at most \(2b s^2 V\) by Taylor. The resulting additional integrated cost is at most \(8b^2 E[G;s\le2]\), with \(G\le16\) on this band, and on \(\mathcal A^c\) there either \(D>10^{-13}\) or \(W>10^{-68}\). On \(s>2\) the integral error is at most \(20b^2 E[s^3;s>2]\) by \(|\rho(z)-z|\le5bz\) and the exact cancellation of the linear terms (for the upper bound, discard the nonnegative excess of \(\rho(sx)\)). The exact remainder in rewriting the zeroth-order term follows from
\[
 (1-q)-bq\,\rho(sx)=-\delta/d_b(sx)-b(q-1)(sx-4)_+/d_b(4).
\]
The extra term costs at most \(5 b E[s^3;s>4]\) after multiplication by \(h^2\); the bound \(s^3\le4D\) for \(s>2\) also pays the preceding tail terms. Thus
\[
 E\{\delta h^2/d_b(sx)\}\ge
       -E[h'^2|\nabla s|^2/d_b(s)]-10^{-12} R.
\]
Adding \(E[sP\delta]=E[(P/s)K+\nabla P\cdot\nabla s]\), using \(P_s=h'^2/d_b(s)+f'^2\), and applying ordinary even stability to \(f-u(Ef)/U\) gives (132.3). Specifically the latter implies \(E|\nabla f|^2\ge E[(q-1)f^2]+b(E f)^2/U\), discarding the nonnegative centered square.

On the support \(x\le2\ell\) of \(p'\), the symmetric Codazzi estimate of V94 gives \(|\nabla s|^2\le K\) because \(\max a_i\le(2\ell)^{1/3}\), and \(s|\nabla x|\le3\sqrt K\). Thus the error from \(p'\) costs at most \(3\cdot10^{-6} K/s\). The lower bound \(P>.0019\) for \(s\le1\) and \(P\ge .135+.607^2(s-1)\) for \(s\ge1\) leave at least \(.0008(K+K/s)\) on the right.

## 4. Conclusion

Together (132.1)–(132.3) give
\[
 E\mathcal L\le
     2.003(.608)^2 E[G;\mathcal A] +3\cdot 10^{-12}R
    -.0008 E(K+K/s)+4(1-EY).
\]
The first coefficient is below .741. Since G131 gives the lower bound \(.748 E[G;\mathcal A]+10^{-8}E(D+W)\), one concludes
\[
                       4(1-EY)\ge 9\cdot10^{-9} R.
\]
If \(R=0\), then \(s=S(x)\), \(x\le\ell\) everywhere by continuity and \(W=0\) almost everywhere; in particular \(\mathcal A\) is the entire surface. Thus \(V=0\), so each positive \(a_i\) equals x. The continuously varying x has values in a finite set, hence is constant by connectedness. At a farthest point \(A\succ0\), so \(x=1/\sqrt d\). By \(V=0\) this implies all curvatures coincide everywhere at a positive constant. The essential convex core is a centered ball, and \(Y=1\) additionally requires equality in (131.1) at its rank. This proves the claim.

**Internal check.** Rank and Variations independently cold-passed the integrated estimates. The coordinator rechecked the centered covariance, absorption, gradient and tail prices.
