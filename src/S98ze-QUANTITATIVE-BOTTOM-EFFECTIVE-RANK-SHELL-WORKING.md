# S98ze. The last rank slip controls the support shell at the bottom T133 rank

**Conclusion.** At any T133 positive maximizing hazard contact, restrict to the **bottom possible rank** \(n=k+1\), \(b\le .10\). With the T133 real radius and rank \(R,\ r=1+R(R-b)\), \(U=Eu,\ a=1/U,\ d=n-1\), one has
\[
 S:=E|x-U\nu|^2=d+bU-U^2
  <\frac{n-r}{1.798-18.3a^2}<.62(n-r).                       \tag{ze.1}
\]
In particular more than \(38\%\) of \(n-r<1\) must go to \((U-R)(U+R-b)\), rather than shell dispersion. This is a necessary quantitative restriction, **not** an exclusion. It uses odd stability with a spare line, legitimate for actual dimension-free winners, not for an arbitrary minimizing chamber in its prescribed dimension.

Write \(A=\nabla\nu\), \(\Pi=I-\nu\nu^\top\), \(H=\operatorname{tr}A=u-b\), \(q=|A|^2,\ Q=Eq\), extending tangential tensors by zero in the normal direction; E is Gaussian surface probability. Use S98zd's matrix conventions except that S is scalar here. By T133 and S98s,
\[
 d=k>100,\quad \sqrt d<R<U,\quad
 1<b/a=bU<1.011,\quad 1/d\le1.011a^2,\quad R/U>.9949.
\]
Indeed \(1<b\sqrt d\le1+.413/d\), \(U^2\le d+bU\) imply \((bU)^2\le(1+.413/d)^2(1+bU/d)\), giving the stated bounds. The drift of \(|x|^2\) gives (ze.1)'s formula for S.

## 1. Simultaneous prices

Let
\[
 e=A-a\Pi,\ D=E|e|^2=\epsilon^2,\quad
 \Lambda=1-Q-ab,\quad h=u-U,\quad V=Eh^2,\quad
 {\cal Z}=\operatorname{tr}(Ae^2),\quad W=E\operatorname{tr}\big[A(I+A)^{-1}e^2\big].
\]
Then \(D+\Lambda=a^2 S\) exactly, and \(\Lambda\ge2a^2V\) by ordinary stability as in R144 §1. If \(D=0\), the hypersurface is a sphere by the shape equation, and \(S=0\). Take \(D>0\); then \(S<n-r<1\). By T134 and V106,
\[
 n-r-S=(U-R)(U+R-b)>
 UR(U+R-b)\frac{\Lambda+\omega W}{b+\omega}
 >\frac{2.25\Lambda+1.72 W}{a^3},                         \tag{ze.2}
\]
using \(.702<\omega<.76,\ R/U>.9949\).

With \(N=E\nu\nu^\top,\ M=EA,\ T=M+bN,\ Z=EA^2,\ C=M+aN,\ L=Ee=C-aI,\ D_e=E(e-L)^2\), one has
\[
 Z=C^2+D_e-a^2N,\qquad F:=Z-aM=CL+D_e.
\]
Indeed \(e^2=A^2-2aA+a^2\Pi\). Since \(\|L\|_{\rm op}\le\epsilon\le a\), \(C\preceq2aI,\ T\preceq(2a+b)I\), and \(Exx^\top=I-N+bT\preceq1.031I\). By \(\nu=a(x-(x-U\nu))\), \(\|N\|_{\rm op}\le a^2(\sqrt{1.031}+\sqrt S)^2<4.1a^2\). With \(X_0=1-Q=ab+\Lambda\le 2.011a^2\), the ordinary test R27 in arbitrary direction gives \((2+X_0)T\succeq b(I+2N)\), hence
\[
 C\succeq M\succeq.494 aI,\qquad
 Z\preceq 2a C +D I\preceq4.25a M.
\]
Use (134.2), comparing \(M-bZ\) with \(M+Z\), to obtain
\[
 \Lambda \le b\frac{1+4.25a}{(1-b^2a^2)(1-4.25ab)}\,W
 \le a\frac{1.72}{1.625}(1+4.25a)W.
\]

Suppose (ze.1)'s first strict bound fails. Define \(g^2=\Lambda/(a^2D)\), \(g\ge0\). Then (ze.2) implies
\[
 g^2[1.625/(1+4.25a)+2.25a] < (.798-18.3a^2)(1+a^2g^2).
\]
Thus \(0\le g<.75\): after subtracting \(.008g^2\) on both sides the coefficient at \(g^2\) on the left is positive, and
\[
 (1+4.25a)\big[.75^2(1.625/(1+4.25a)+2.25a-.008)-(.798-18.3a^2)\big]
 =.1115625-2.145a+23.67890625a^2+77.775a^3>0
\]
by the negative discriminant of the quadratic. In particular \(V\le g^2D/2\), \(a^2S=(1+a^2g^2)D\).

## 2. A one-sided orientation bound

The spare-line trace at x in (zd.4) gives
\[
 0\le d(1-Q)-b(U-b)-2E(u p_3-q),\qquad p_3=\operatorname{tr}A^3.
\]
As \(E u q=U-b\) and \(E uH=U(U-b)+V\), the exact consequence is
\[
 2E u{\cal Z}\le abS+(d-2)\Lambda+2a^2V,
 \qquad E u{\cal Z}\le (.51+g^2/2)D,                          \tag{ze.3}
\]
since \(da^2\le1\).

For the tangential trace-free part \(B=A-(H/d)\Pi\), write \(w=|B|,\ m=Ew,\ v^2=\operatorname{Var}w,\ B_*=B\min(1,m/w)\), setting it to zero at zeros. By trace orthogonality \(m\le\epsilon\). The key estimate for the cost of moving the tangent plane in ambient coordinates is
\[
 E\operatorname{tr}(A^2B_*^2)
 \le a^2D\big[2.123(.51+g^2/2)+.0405(1+.708g)+(.102+.157g)^2\big].   \tag{ze.4}
\]
Here we use \(v\le(1.02+.15g)a\epsilon\), proved independently in the next section.

Indeed \(\operatorname{tr}(A B^2)={\cal Z}-2(H/d-a)w^2-H(H/d-a)^2\). Put \(\omega_*=\min(1,m/w)\). As \(0\preceq A\preceq(H/d+w)\Pi\),
\[
 \operatorname{tr}(A^2B_*^2)
 \le (H/d+m){\cal Z} +2(H/d+w)m^2(a-H/d)_+ .
\]
This uses \(\omega_*^2(H/d+w)\le H/d+m\) on the first term and \(\omega_*^2w^2\le m^2\) on the second. The mean of the second term is at most
\(2 m^2\|a+w\|_2\|h-aS\|_2/d
 \le .0405(1+.708g)a^2D\),
since \(H/d-a=(h-aS)/d,\ a\le.10,\ \epsilon\le a\). On \(u\ge .9U\), the first coefficient is \(\le (1.011+1/.9)a^2u\), so (ze.3) applies there. On \(u<.9U\) use instead \(\operatorname{tr}(A^2B_*^2)\le m^2(a+w)^2\). This event has square-root probability at most \(10a\sqrt V\le.071g\), so its contribution is at most \(m^2(2a\cdot .071g+v)^2\le a^2D(.102+.157g)^2\), as claimed.

## 3. Clipping and dispersion

We give details for the constants, using R144 §2's clipping idea but centering at \(a=1/U\). On even tests define
\[
 {\cal P}(f)=E[|\nabla f|^2+(1-q)f^2]-ab(Ef)^2\ge2E[f-(Ef)au]^2,
\]
by ordinary stability and \(\mathscr D u=H-qu\) as in R144. Put \(s_1^2={\cal P}(w)\). The trace-free Simons equation
\(\mathscr D B=(1-q)B-b(A^2)^{\rm tf}\)
and norm gradient inequality give, for \(D_B=Ew^2\le D\),
\[
 s_1^2\le bE\operatorname{tr}(A^2 B)-ab m^2,\qquad
 v\le s_1/\sqrt2+a m\sqrt V .
\]
Polarizing \({\cal P}(1,w)\) in \(w^2=q-H^2/d\), using \((U-b)/d=a-aS/d\le a\), yields
\[
 L_*:=E(w^3+h^2w/d)\le (D+\Lambda)m+\sqrt\Lambda\,s_1+2a\sqrt V\,v.
\]
Indeed \(Q-(U-b)^2/d=D-a^2S^2/d\) and \(\operatorname{Cov}(q,w)=\Lambda m-{\cal P}(1,w)\). Since \(2h w^2-h^2w\le w^3\), we get
\[
 0\le E\operatorname{tr}(A^2B)\le 2aD_B+(1+1/d)L_*.
\]
The lower sign holds pointwise by eigenvalue ordering. Let \(z=s_1/(a\epsilon),\ y=v/(a\epsilon)\), so
\[
 y\le(z+.1g)/\sqrt2,\qquad
 z^2\le1.011[1+.01y^2+1.01(1+.01g^2+.1gz+.142gy)].
\]
For the second use the previous upper bound in \(bE\operatorname{tr}(A^2 B)-ab m^2\), keeping \(2D_B-m^2=D_B+v^2\). The positive quadratic root is bounded by \(z_*:=1.44+.11g\), with corresponding \(y_*:=1.02+.15g\): at this pair the left side of the second inequality exceeds the right by at least \(.030+.018g-.032g^2>0\), and \((z_*+.1g)/\sqrt2\le y_*\). Consequently
\[
 bE\operatorname{tr}(A^2 B)-ab m^2\le a^2 D z_*^2 .
\]

As in R144, intrinsic projection gives \( |\nabla B_*|^2\le\nabla B_*:\nabla B\). By Simons and \(\|(1-q)_+\|_2\le ab+D+\Lambda+2a\sqrt V\le a^2(2.011+1.415g)=:a^2H_*\), 
\[
 E|\nabla B_*|^2
 \le bE\operatorname{tr}(A^2B)-abm^2+m\sqrt\Lambda\,s_1
        +m v\|(1-q)_+\|_2
 \le a^2D(z_*^2+.1g z_*+.1 y_*H_*).
\]
Here \(m E[(q-1)w]=-abm^2-m{\cal P}(1,w)\), and the deficit from replacing mw by \(w\min(w,m)\) is only on \(w<m\). All Lipschitz tests follow by Sobolev approximation. Extending \(B_*\) by zero on the normal adds exactly \(2\operatorname{tr}(A^2B_*^2)\) to the gradient square. Ordinary stability on each centered ambient component with \(|B_*-E B_*|\le2m\) now gives, writing \(\sigma=\|B_*-E B_*\|_2/(a\epsilon)\),
\[
 2\sigma^2\le z_*^2+.1g z_*+.1 y_*H_*+
 2[2.123(.51+g^2/2)+.0405(1+.708g)+(.102+.157g)^2]+.2H_*\sigma .
\]
Thus \(\sigma\le1.62+.2g+.38g^2\): upon substitution the left minus right has coefficients in ascending order
\((.051246,.000401,.116341,.19646,.2888)\), all positive.

Since \(\|B-B_*\|_2\le v\), the variance of B divided by \(a^2D\) is at most
\((2.64+.35g+.38g^2)^2\le 6.97+1.85g+2.43g^2\).
To transfer this to \(e=B+(h-aS)\Pi/d\), use pointwise orthogonality. The variance of the second term is
\[
 V/d+[a^2S^2-|E((h-aS)\nu\nu^\top)|^2]/d^2\le a^2D(.506 g^2+.011).
\]
The cross term between means costs at most
\(2\epsilon\sqrt{\|N\|_{\rm op}(V+a^2S^2)}/d\le.47a^2D\)
by \(\operatorname{tr} EB=0\) and Cauchy. Overall
\[
             \operatorname{tr}D_e\le (7.7+6.6g^2)a^2D,       \tag{ze.5}
\]
using \(1.85g\le .24+3.57g^2\).

## 4. Returning the matrix information to the exterior Jacobian

The Schur lower bound from (134.2) has the equivalent variational form, for any symmetric G,
\[
 W\ge2\operatorname{tr}GF-\operatorname{tr}G(M+Z)G .
\]
Use \(G=t(I+C)^{-1}L,\ t=.885\). Recall \(F=CL+D_e\) and \(M+Z=C+C^2+D_e-(a+a^2)N\). Thus
\[
 W\ge(2t-t^2)\operatorname{tr}[L^2 C(I+C)^{-1}]
          +\operatorname{tr}[(2G-G^2)D_e].
\]
No interchange of noncommuting factors is needed. The first term is at least \(.464a|L|^2\), since \(C\succeq.494aI\). For the second, each eigenvalue of G lies in \([-.506ta,ta]\), so \(2G-G^2\succeq-.917aI\). Together with (ze.5),
\[
 W\ge aD[.464-1.381a^2(7.7+6.6g^2)] .
\]
Finally (ze.2) yields
\[
 \frac{n-r-S}{S}>
 \frac{1.72[.464-1.381a^2(7.7+6.6g^2)]+2.25ag^2}{1+a^2 g^2}
 \ge .798-18.3a^2
\]
by \(a\le.10\). This is the required contradiction proving (ze.1).
