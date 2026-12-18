# S98zzza. The reciprocal odd gap and the centered frame at the 16/17 bottom contact

**Scope.** Necessary inequalities, **not an exclusion**. Assume an actual T133 positive paired contact on the 16/17 chord with effective dimension \(n=17\), all the standing hypotheses of S98zzz, in particular compact convex smooth core and free-line as well as ordinary even stability. Use the notation of S98zo and S98zt:
\[
\begin{gathered}
 d=16,\ u=x\cdot\nu,\ X=x-u\nu,\ G=|X|^2,\ a=(Eu)^{-1},\
 \epsilon=a^2,\ p=au,\ B=b/a,\ F=(p-1)/\epsilon,\quad
 S=E|x-\nu/a|^2,\ \ell=|x|^2-E|x|^2,\ L=\epsilon\ell,\\
 Z=F-B\ell/4,\quad l=(1-Eq-ab)/(\epsilon^2 S)=\Lambda/(\epsilon^2 S),
 \qquad v=EF^2/S,\quad \xi=EF\ell/S,\\
 M=Ex\nu^\top/a,\quad N=E\nu\nu^\top,\quad \Sigma=Exx^\top,\quad
 K=a^{-1}E[\nu x^\top/p]\,\Sigma^{-1},\quad H_0=Kx-\nu/(ap).
\end{gathered}
\]
Thus \(B\) is **not** \(ab\), \(S\) is scalar, and \(bT=E\operatorname{tr}A(A-a\Pi)^2\) still denotes the curvature budget of S98zzz. We show
\[
\begin{gathered}
 S<.656(17-r),\qquad l<.875,\quad lS<.494,\quad u>1.34,\\
 \mu_{18}(-\mathscr D-q)>.31,\qquad E Z^2<.28 S,\\
 \|K\|<2.18,\quad\|K^{-1}\|<2.20,\quad\|K-1.15 I\|<1.03,\qquad
 E|\nabla H_0|^2\ge1.494 E|H_0|^2 ,
\end{gathered}
\]
where \(r\) denotes the real reference rank, and operator norms are used. In particular the **entire centering charge** in the S98zr moving-frame test with coefficients .85 and .17 is less than \(.019 E L^2\).

## 1. Sharpening the displacement

B158 gives \(.25083<b<.25342\), \(.2419<a<.25\), whence \(1<B<1.05,\ .060<B\epsilon<.0635,\ .0585<\epsilon<1/16\). In fact \(16\epsilon\ge1-ab\) suffices for the lower bound on a. By R192 §1 and R266,
\[
                 T<.88\epsilon S,\qquad
 2v\le l\le .90 B^2 T/(\epsilon S)<.875 .
\]
We have \(0<S<17-r<1,\ \Sigma=I-N+B\epsilon M\preceq1.017I\) by the same argument as S98zh §1. Set \(C=EA+aN=a(M-(B-1)N)\). Since \(\Lambda<.0033\) by S98zzz, R27 gives
\[
 M\succeq B(I+2N)/2.0668,\quad N\succeq\epsilon M^2/1.017,\quad C/b\succeq.497 I,
\]
the last by substitution: \(1/2.0668+(2/2.0668-1+1/1.05)(.25/2.0668)^2/1.017>.497\).

Repeat the Cayley transfer of S98zt §2, expressly retaining \(S<1\) instead of its smaller-pressure conclusion. Its bound by the logdet Simons identity, free-line trace and (zh.3) reads
\[
 \frac{E|Y-EY|^2}{a^4S}
 \le\frac{2B+6l+8\epsilon(\sqrt{lS/8}+l/4)}{2-(B+2S)\epsilon}
 \le 1.196+3.466l,
 \qquad Y=2a(\widetilde A-aI)(\widetilde A+aI)^{-1},\quad\widetilde A=A+a\nu\nu^\top.
\]
Here \(\sqrt{lS/8}+l/4\le .125+.54 l\). This argument uses \(d a^2\le1\), not \(a\le.20\). For \(W=E\operatorname{tr} A(A-a\Pi)^2/(I+A)\), the two-sample covariance bound of S98zt has coefficient at most \(4.25^5/3125<.445\). It therefore gives
\[
       \frac W{a^3 S}\ge
       \frac{.497(1-\epsilon l)-.445\epsilon(1.196+3.466l)}{1+.497a}
       > .41-.115l .
\]
Apply B119 and T134 with \(.597<\omega<.76\). Since the true reference radius \(R>4\), \(aR(1+aR-ab)>1.84\) (use \(aR\ge\sqrt{1-ab}\)). Consequently
\[
 \frac{17-r-S}S >
 \frac{1.84}{b+\omega}\left[a l+\omega (.41-.115l)\right]>.529+.278l .
\]
The two displayed bounds on \(S,lS\) follow. In particular \(\Lambda<.00194,\ T<.0361\).

## 2. Width, reciprocal and odd gap

As \(|C/a-I|^2\le S<1/1.529<.6541\) in Frobenius norm,
\[
 N\preceq \epsilon(\sqrt{1.017}+\sqrt{.656})^2 I\preceq.208 I,\quad
 .497 I\preceq M\preceq1.82 I .
\]
The displacement matrix inequality (zt.1) gives
\[
 N\preceq\epsilon(1.94M-.344I)/.93125,\qquad \Sigma\succeq.898I .
\]
For the width, the elementary one-dimensional argument of S98zj §3 applies: if \(|x_i|\le1.34\) in any unit direction, set \(h_0=1.34,\ N_*=.208,\ m=.03,\ D_0=\sqrt{1.017N_*}\) and \(t_4=3(1-N_*+m-h_0^2N_*)-.254h_0^2D_0\). Pairing the drift with the fourth power and with \(\exp(x_i^2/2)\), using \(b E x_i\nu_i>.03\), would give
\[
 1.57< 1+(1-N_*+m)/2+t_4/8+t_4^2/(48\cdot1.017)
 \le E e^{x_i^2/2}
 \le(1+h_0^2)e^{h_0^2/2}N_*+.254(e^{h_0^2/2}-1)D_0-m e^{h_0^2/2}<1.53.
\]
For instance \(e^{h_0^2/2}<2.455\) by Taylor through order 10 with twice the next term. Thus \(u>1.34,\ p>.32\).

As in S98zzz §3 the new T gives \(EA^2\preceq .526 EA\), \(N\preceq.526 aM\) and
\[
 \Gamma=b\operatorname{tr}(N-\epsilon M)(aM)^{-1}(N-\epsilon M)
 \le\frac{b^2 T}{(1-.526 b)(1-ab)^2}<.003067 .
\]
The reciprocal support \(v_*=p^{-1}\) enjoys a better comparison than (Z.1). Its exact representation gives
\[
 J(v_*)\ge4 E|\nabla v_*|^2\ge4\operatorname{Var}(v_*),\qquad
 (Ev_*-1)^2\le E(p-1)^2 E(v_*-1)^2
 \le .001 E(v_*-1)^2 .
\]
The second inequality on the first line uses ordinary centered stability; the remaining term of J is \(ab(Ev_*^3-(Ev_*)^2)\ge0\). Substitution into the proof of (Z.1) yields
\[
 J(v_*)\le 2\Gamma/(1-\sqrt{.526 b/(2\cdot.999)})^2<.0114,\qquad
 E(v_*-1)^2<.0114/(4\cdot.999).
\]
By R273 the first odd drift mode after the n low modes is strictly above 1.50. If \(\mu_{18}\le.31\), (Z.2) therefore applies with
\(l_0=.824,\ h_0=1.213,\ M_4=3/.38\). Its right side is \(<.557\), while its left side is \(>.560\), impossible.

## 3. The position frame

Write \(\Delta=K\Sigma-M\). For any unit row direction i, and any unit column direction j, using \(v_*-1=-\epsilon F/p\),
\[
 |\Delta_{ij}|\le\epsilon\sqrt{.247}\big(E\nu_i^4/p^2\ E x_j^4/p^2\big)^{1/4}/a
 \le .07\sqrt{N_{ii}/\epsilon}.
\]
Indeed (zk.3) for the normal null modes gives \(E\nu_i^4/p^2\le3N_{ii}^2\). The coordinate drift recursion \(E x_j^{2k}\le (2k-1) E x_j^{2k-2}/(1-b^2/(4(2k-1)))\) gives \(E x_j^4<3.08,\ E x_j^8<112\), hence
\[
 (E x_j^4/p^2)^{1/2}\le\sqrt{3.08}+
 (112(1/.32-1)^2\cdot.0114/(4\cdot.999))^{1/4}.
\]
Now \(M\succeq .484(I+2N)\) by R27 with \(3-Eq<2.06544\). Therefore
\[
 \operatorname{sym}(K\Sigma)\succeq
 \left(.484-.07^2/(4\cdot .968\cdot.0585)\right)I
 \quad\Rightarrow\quad\|K^{-1}\|<2.20 .
\]
Also \(\|M-1.15\Sigma\|\le .791\) by its exact formula
\((1-1.15ab)M-1.15I+1.15N\); adding \(\|\Delta\|\le .07\sqrt{.208/.0585}\) and dividing by .898 proves the other two bounds on K.

Let \(P_-\) be the projection onto the first n odd drift modes, \(P_+=1-P_-\), writing \(\mathcal L=-\mathscr D\). Regard x as the operator \(e\mapsto x\cdot e\) into \(L^2\). The exact identity \((\mathcal L-I+ab)x=-b(\nu-a x)\) and R273 give
\[
 \|P_+ x\|\le ab\sqrt S/(.5+ab)<.092,\qquad
 x^\top P_- x\succeq(.898-.092^2)I .
\]
In the last expression \(x^\top\) denotes the Hilbert adjoint. Every unit first odd eigenfunction f therefore satisfies
\((1-\lambda_1)\sqrt{.898-.092^2}\le b\sqrt{.208}\), by testing the unshifted position equation; \(\lambda_1>.876\). Since \(P_- x\) is square between spaces of dimension n and \(E H_0 x^\top=0\), the low fraction of the mass of \(H_0\) is at most \(.092^2/.898\) by the same estimate as in S98zv §1. This proves the asserted \(1.494\) gap.

## 4. Joint control of both centering errors

First, by (zl.2) with \(EA\succeq .477a I,\ EA^2\preceq .526 EA\),
\[
  l\le 1.36 z_0,\qquad
 z_0=\frac{E u\,\operatorname{tr}A(A-a\Pi)^2}{a^2 S}.
\]
Indeed the support comparison coefficient there is at most
\(1+[\sqrt{.247}(\sqrt{.656}+\sqrt{.208})+.247]/(16\cdot.477)<1.115\);
then \(1.05\cdot1.115/[(1-.0635^2)(1-.526\cdot.254)]<1.36\).
By the signed covariance identity in S98zh and S98zm,
\[
  \frac{\mathcal Q(F,\ell)}{2S}=
       z_0+\epsilon[(1+B/2)l-v]-\xi\ \ge\ l/1.36-\xi.
\]
We have \(\xi\ge0\), \(1.945< E\ell^2/S\le2/(1-b^2/8)<2.02\), by
\(E\ell^2/S=2(1-\epsilon v)+B\epsilon\xi\), since \(v<.4375\). Repeating the \(\mathscr D\ell^2\) pairing of S98zm §1 gives
\[
 EF\ell^2/S\ge 3.79\xi-8v-1.01S-\epsilon(2S+.0025)v,\qquad
 \mathcal Q(\ell)/(\epsilon S)\le 4.82+16.18v .
\]
Here \(8/(2+1.706/16)>3.79\), \(2.02(1.05+2\cdot.656)<4.82\), and \(2(1.312+.0025)/16<.18\). Apply Cauchy to the centered even form and \(\mathcal Q(F)=(l-2v)S\). Hence
\[
 \begin{aligned}
 E Z^2/S
 &\le v-\xi/2+1.05^2\cdot2.02/16\\
 &\le v-l/(2\cdot1.36)+.0625\sqrt{(l-2v)(4.82+16.18v)}
                      +1.05^2\cdot2.02/16<.28 .
 \end{aligned}
\]
For the last bound substitute \(v=(l-(l-2v))/2\) in the first term and complete a square in \(\sqrt{l-2v}\).

For the S98zr test put \(r_0=1+BL/4,\ \phi=(r_0^{-2}-p^{-2})/(2\epsilon)\). Since \(L\ge p^2-1-\epsilon S\), \(r_0>.75\). Thus
\[
 |E p^2\phi|=|E(Z/r_0+\epsilon Z^2/(2r_0^2))|
 \le\epsilon S\left[.2625\sqrt{.28\cdot2.02}/.75+.28/(2\cdot.75^2)\right]<.525\epsilon S.
\]
Also \(\mathcal Q_1(px)\ge0\) gives \(2E p X\cdot\nabla F\le B E pG\), so
\[
 0\le E p^2\ell\le B\epsilon S[1+\epsilon(\xi-v)]<1.115\epsilon S
\]
by the S98zv §1 drift identity and \(\xi\le\sqrt{.4375\cdot 2.02}\).
Consequently
\[
 2\epsilon[.85(E p^2\phi)^2+.17(E p^2\ell)^2]
        < .019\, E L^2 .
\]
This is the right side in the centered moving-frame inequality (zr.2), with the changed coefficients. The **lower bound** on its integrated left side, especially where \(L>0\) is moderate and \(p\) is close to \(r_0\), is not supplied here.

No numerical replay or ambient rank enumeration enters the estimates; each decimal comparison is by elementary arithmetic.