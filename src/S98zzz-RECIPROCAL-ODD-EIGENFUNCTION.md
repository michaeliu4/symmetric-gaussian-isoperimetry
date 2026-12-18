# S98zzz. The reciprocal support is the dual of the weighted odd eigenfunction square

On the positive T133 contact at the 16/17 tie, **if the effective n is 17**, the first 17 odd scalar eigenvalues of \(\mathcal J_1=-\mathscr D-q\) are zero and
\[
                          \mu_{18}(\mathcal J_1)>.15 .
\]
Here \(\mathscr D\) is the negative-semidefinite Gaussian surface drift, \(q=|A|^2\). This is the Jacobi operator shifted by one, not the odd drift itself. We use spare-line stability (available for an actual dimension-free winner), not just the fixed-ambient second variation. This does **not** exclude the bottom contact.

The transfer below holds in any dimension under its displayed bounds. Its purpose is to avoid truncating an odd Jacobi mode in regions where support can be small. No pointwise lower support estimate, curvature cap, or upper bound for \(|x|\) is invoked.

## 1. Two exactly dual tests

Use the geometric hypotheses of S98zzv, including spare-line stability. Put \(u=x\cdot\nu>0,\ H=u-b,\ a=1/Eu,\ p=au,\ B=ab,\ \Lambda=1-B-Eq\), so \(\mathscr D p=(1-q)p-B\). By the ordinary even centered form the following is nonnegative on even g:
\[
 J(g)=E[|\nabla g|^2+(1-q)g^2]-B(Eg)^2
     =\mathcal Q(g-pEg)+2E(g-pEg)^2 .
\]
It has the exact support representation
\[
             J(pg)=E p^2|\nabla g|^2+B(E p g^2-(Epg)^2).
\]
In particular \(J(1)=\Lambda\ge2E(p-1)^2\).

Write \(S=E\nu\nu^\top,\ F=Ex\nu^\top=EA+bS\), and suppose \(S\preceq cF,\ \tau=bc<1\). Let
\[
 \Gamma=b\,\operatorname{tr}(S-aF)F^{-1}(S-aF)
         =\Lambda+\operatorname{tr}(EA^2-S+bSF^{-1}S).
\]
For \(v=1/p\), the odd translation correction of S98zze §1 gives
\[
                      J(v)\le\frac{2\Gamma}{(1-\sqrt\tau)^2}.                 \tag{Z.1}
\]
Indeed the odd test \(v\nu\), projected off translations in the ordinary form \(E(|\nabla\,\cdot\,|^2-|\,\cdot\,|^2)\), gives
\[
 2E v^2|\nabla\log p|^2+B E v^3
 \le b\,\operatorname{tr}(E v\nu\nu^\top)F^{-1}(E v\nu\nu^\top).
\]
This follows also by integrating the drift of \(\log p\) against \(v^2\). Put \(V=E(v-1)^2\); decompose \(E v\nu\nu^\top=aF+(S-aF)+E(v-1)\nu\nu^\top\). The last summand's squared norm in this trace metric is at most \(\tau V\) by matrix Cauchy. The right side is therefore at most \(B+2B(Ev-1)+(\sqrt\Gamma+\sqrt{\tau V})^2\). Twice the left side equals \(J(v)+B[E v^3+(Ev)^2]\) by the support representation. Since \(Ev\ge1\), the remaining B term is favorable. Finally
\[
                V\le E(v-p)^2\le E(v-pEv)^2\le J(v)/2.
\]
The middle inequality follows by expansion using \(Evp=1,\ Ep^2\ge1\). This proves (Z.1).

Let the additional odd eigenvalue at index \(n+1\) be \(\mu<1/2\), with unit eigenfunction \(\phi\) orthogonal to all \(\nu_i\); the n normal coordinates are independent null functions by compact convexity and stationarity. Take unit \(f\) in their span enlarged by \(\phi\), set \(g=f/p\), \(\xi=E f\phi\). S98zk §2 gives
\[
 M:=\max E p^2g^4\le3/(1-2\mu),\qquad J(pg^2)\le4(1+\mu)/(1-2\mu).
\]
For the second bound, the drift of g under weight \(p^2\) is
\[
 -(\mathscr D+2\nabla\log p\cdot\nabla)g=(1-B/p)g+\mu\xi\phi/p.
\]
Testing by \(g^3\) bounds \(3E p^2g^2|\nabla g|^2\) by \((1+\mu)M-BEpg^4\). Use the support representation of J; its B term is absorbed.

Now pair \(\mathcal J_1 f=\mu\xi\phi\) with \(f/p^2\). The conjugation defect is exactly removed by the cross term of the preceding tests:
\[
\begin{aligned}
 E|\nabla g|^2
 &=E(q+|\nabla\log p|^2)g^2+\mu\xi E g\phi/p\\
 &=E g^2+\mu\xi E g\phi/p
 -\tfrac B2(E g^2/p+Ev\, Epg^2)-\tfrac12 J(v,pg^2).
\end{aligned}
\]
Indeed \(\mathscr D v=(q-1)v+Bv^2+2v|\nabla\log p|^2\). The negative B term is at most \(-B E g^2\) by \(Ev\ge1\).

## 2. The spectral implication

Let \(0<l_0\le1-\sqrt{2M\Lambda},\ h_0\ge1+\sqrt{M J(v)/2}\). All such f have
\[
 l_0\le Eg^2\le h_0.
\]
Use \(Eg^2-1=E(pg^2)(v-p)\); for the lower bound \(v-p\ge-2(p-1)\) by convexity. On the chosen finite-dimensional span let D be the compression of \(p^{-2}\), thus \(l_0 I\preceq D\preceq h_0I\). Then
\[
 |\xi E g\phi/p|\le \|D^{-1/2}\phi\|_2\|D^{1/2}\phi\|_2\, E g^2
             \le\frac{l_0+h_0}{2\sqrt{l_0 h_0}} E g^2.
\]
The last inequality follows by applying \(D+l_0h_0D^{-1}\preceq(l_0+h_0)I\) to the unit vector \(\phi\) and AM–GM. Inverting the compression rather than compressing an inverse avoids any higher moment assumption.

Choose f with g orthogonal to the first n odd drift modes (n linear constraints). Consequently if \(\lambda_{n+1}(-\mathscr D)>1+\sigma\), then
\[
 \boxed{\quad \sigma+B<
 \mu\frac{l_0+h_0}{2\sqrt{l_0 h_0}}
 +\frac1{2l_0}\sqrt{\frac{4(1+\mu)J(v)}{1-2\mu}} .\quad}                   \tag{Z.2}
\]
Here (Z.1) and the drift input are the only places where geometry is needed beyond even stability, the null normals, and positivity of p.

## 3. Bottom 16/17 application

Use \(d=16,\ .25<b<.254,\ a<x_{\rm ref}<.25\), from T133, B158 and \(R_{\rm ref}>\sqrt{16}\). Thus \(D_*=16a^2-1+B\le B<.0635\), \(B>.060\) from \(16a^2\ge1-B\). Use R266 \(L=\Lambda/b^2\le.90T\), \(T=E\operatorname{tr}A(A-a\Pi)^2/b\), and S98zzt \(M_A=EA\succeq.477 bI,\ E q\chi/Eq<.38\) (the latter by Cauchy from \(\mathcal Y<1.98,\ Eq>.926\)). Here \(\chi=\operatorname{tr}(A/\sqrt q)^3\in[1/4,1]\); hence \(\chi(\chi-c')^2\le.5625\) for either angular center.

Apply (S.3) of S98zzs with S98zzy's \((w,c_0)=(3.2,2.051)\), retaining the dropped \(-CBL/2\) and using \(V_A=D_*-b^2L\). With \(u_0=.36,\ C=c_0/(4wu_0),\ H=.254(.5625)/(4wu_0)\) this gives
\[
 (1-C)T\le u_0D_*+j L,\quad
 j= H+.0635+\frac{2wu_0(.254)^2}{2-1.25(.254)}
 +\frac{[H+.254(.38)+.0635 C]^2}{4 C(1-.0635/2)}
 -.060(C/2+u_0)<.162 .
\]
Thus \(T<.056,\ \Lambda<.0033\). Hence \(Z=EA^2\preceq cM_A\) with \(c=.60\) by (134.2), since \(.25+\sqrt{.056/.477}<.60\); also \(S\preceq c F\) by the normal Schur inequality, so \(\tau<.153\).

By S98zzd §2 and S98zzq §2 (\(\operatorname{Sym}(SM_A^{-1})\succeq0\)), the inverse tangent and moment Cauchy give
\[
 (1-B)^2(\Gamma-\Lambda)\le
 (1-B)^2\operatorname{tr}(\mathcal K(Z)-S)
 \le b^2 T/(1-bc)-\Lambda,\quad
 \mathcal K(Z)=Z+b Z(M_A-bZ)^{-1}Z .
\]
The last inequality uses the exact trace expansion and
\(\operatorname{tr}(Z-aM_A)M_A^{-1}(Z-aM_A)\le bT\). Consequently \(\Gamma<.005\), and (Z.1) gives \(J(v)<.027\).

S98zzv §3 at \(d=16,\ \sigma=.36\) with \(.38\) replaced by \(.254\) in C gives \(F(16)+H(16)<14.930<15\), so \(\lambda_{18}(-\mathscr D)>1.36\). If \(\mu\le.15\), then \(M\le 30/7,\ J(pg^2)<6.572\), and \(l_0=.831,\ h_0=1.242\) work in (Z.2). The right side is \(<.407\), while the left side is \(>.420\). This proves the claimed gap.

**Consequence.** For instance, the full least-squares residual of the odd field \(p x\) after regression on the normal coordinates now satisfies
\[
 .15^2 \inf_C E|p x-C\nu|^2
       \le a^2 E|(2A-b\Pi)(x-u\nu)|^2 ,
\]
by the exact drift \((\mathscr D+q)(p x)=a(2A-b\Pi)(x-u\nu)\). No corresponding stationary sphere or rank conclusion is inferred from this inequality alone.