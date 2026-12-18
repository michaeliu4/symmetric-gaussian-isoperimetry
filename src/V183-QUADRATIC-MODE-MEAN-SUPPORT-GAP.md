# V183. The quadratic mode and a quantitative mean support gap

At the 16/17 T133 paired contact, if the actual essential dimension is the minimal possible \(n=17\), then
\[
 \boxed{\qquad D_*=16a^2-1+ab>.001,\qquad a=1/E u.\qquad}
\]
This rules out a one-sided neighborhood of the mean support of the 17-sphere at this pressure. It does **not** exclude the full \(n=17\) chamber. The proof uses no closeness in topology or pointwise curvature to a sphere. The identity in §1 is dimension- and pressure-independent.

### 1. An exact ambient second-mode identity

Use \(d=n-1,\ H=u-b,\ A=d\nu,\ N=\nu\nu^{\mathsf T},\ \Pi=I-N,\ u=\nu\cdot Y\), where Y is position. Write \(M=EA,\ S=EN,\ Z=EA^2=EqN,\ s=|A|,\ q=s^2,\ Q=Eq,\ B=ab,\ \Lambda=1-B-Q\). Define
\[
 D_*=da^2-1+B,\quad U=A-a\Pi,\quad C=EU,\quad
 V_A=E|U|^2=D_*-\Lambda,\qquad \operatorname{tr} C=-D_*/a .
\]
Then in the ambient space
\[
 \boxed{\begin{split}
 a(2a-b)C={}& E[(q-1+B)U]-D_A+ D_N-aD_* S-a\Lambda I,\\
 D_A={}&E[U^2(2A+(2a-b)I)],\qquad
 D_N=E[\operatorname{tr}(U^2(2A+aI))N].
 \end{split}}                                                     \tag{183.1}
\]
In particular the constant linear coefficient of the anisotropy mode is exactly the sphere gap \(2-b/a\) in units of \(a^2\).

Here is a derivation using only scalar testing. For a constant ambient unit e put \(v=\nu\cdot e,\ w=\Pi e\). Intrinsically \(\nabla w=-vA,\ \mathscr D w=-A^2w\), where \(\mathscr D\) is weighted rough Laplacian: \(\operatorname{div}_\gamma A=0\) by \(\nabla H=A\Pi Y\). Apply the product rule to \(A(w,w)\), using the intrinsic Simons identity \(\mathscr D A=(1-q)A-b A^2\). Codazzi makes its cross term \(-2v\,\nabla q\cdot w\), so
\[
 0=E[((1-q)A-bA^2-2A^3)_{ee}+2v^2\operatorname{tr}A^3-2v\,\nabla q\cdot w].
\]
Since \(\operatorname{div}_\gamma w=bv-Y_e\),
\(E v\,\nabla q\cdot w=E q(vY_e-bv^2-A_{ee})\).
We have \(E Y\nu^{\mathsf T}=M+bS,\ E q Y\nu^{\mathsf T}=M\) by integration by parts, or by \(\mathscr D Y=-Y+b\nu,\ \mathscr D\nu=-q\nu\). Thus
\[
 E[(q-1)A]+bZ=2E[A^3-(\operatorname{tr}A^3)N].
\]
On the right subtract \(2a E[A^2-q N]=0\); then substitute \(A=U+a\Pi,\ q=|U|^2+2a\operatorname{tr}U+da^2\), giving (183.1).

### 2. Near-sphere inputs from integrated stability

Assume now \(n=17,\ 0<D_*\le.001\); if zero then \(U=0\) a.e., impossible at a strict gap. Use B158, T133, R240: \(.25<b<.254,\ .242<a<.25\), the lower bound following from \(16a^2+ba\ge1\). Use the corrected S98zzp–r in the notation there. In particular \(L=\Lambda/b^2\le1.019 T,\ bT=E\operatorname{tr}(AU^2)\), and (R.1) gives
\[
 T\le\frac{.4 D_*}{1-2.198/5.12-.1728(1.019)}<1.015 D_*,
 \quad L<1.035D_*,\quad \Lambda<.067D_* .
\]
From S98zzr §1 the optimal symmetric tangent fit obeys
\[
 V_*:=\min_{R=R^{\mathsf T}}E|A-\Pi R|^2
 \le b^2(1.244V_A+2.90 L)<.274D_*.
\]
The mean normal operator is close to isotropic without any regularity assumption: \(E|\nu-aY|^2=D_*\) since \(E|Y|^2=d+b/a\). Hence for \(z=\|S\|_{\rm op}\),
\[
 (1-B+a^2)z\le a^2+a|C|+\sqrt{D_*z}.
\]
Indeed \(E[(\nu-aY)\nu^{\mathsf T}]=(1-B+a^2)S-a^2I-aC\). Since \(|C|^2\le D_*\), the preceding inequality fails for \(z\ge.081\) (at .081 even replacing \(1-B+a^2\) by \(1-.254(.25)+.242^2\)). Consequently \(|S^\circ|<.149\), with the superscript denoting traceless part, by \(\operatorname{tr} S^2\le z\).

Expanding \(E|U-\Pi R|^2\ge V_A-2C:R+(1-z)|R|^2\) and minimizing gives
\[
 |C|^2\ge(1-z)(V_A-V_*)>.605D_*,
 \quad |C^\circ|^2=|C|^2-D_*^2/(17a^2)>.6039D_* .
\]
We will use \(|C^\circ|^2>.604D_*\); this follows directly from
\(.919(1-.067-.274)-.001/(17(.242)^2)>.604\).

### 3. A centered covariance with no fourth moment

Put \(m=Es,\ t=\sqrt{1-B},\ p=au,\ r=J(s,s)/b^2,\ v_s=\operatorname{Var}(s)/b^2\) with J the support-centered Jacobi form. By the identities used in B116 and R176,
\[
 r\le T/(1-B)<1.086 D_*,\quad v_s\le(\sqrt r+\sqrt L)^2/2<2.124 D_*,
 \quad E(s-t)^2(s+t)\le b^2(L+\sqrt{Lr}).
\]
The bound on r follows also from \(r=T-k+B(v_s-L)\), \(v_s\le r+L,\ k\ge0\).
A useful exact moment identity is
\[
 E s|U|^2=mD_*-J(s,1)-2E[s(p-1)]
 =m D_*-\mathcal Q(s-mp,1-p)-2m\operatorname{Var}(p).
\]
Indeed \(|U|^2=q-1+B+D_*-2(p-1)\), and use V117's centered form on the two arguments \(s,1\). The ordinary stability term is bounded in modulus by \(b^2\sqrt{rL}\). Thus, with \(W=U-C\), \(E|W|^2<.395D_*\),
\[
 E(s+t)|W|^2
 \le (m+t)(D_*-|C|^2)+b^2\sqrt{rL}+2b|C|\sqrt{v_s E|W|^2}.
\]
By Cauchy against \((s-t)\sqrt{s+t}\), it follows that
\[
 |E[(q-Q)W]|<.345 D_* .
\]
Indeed after dividing out \(D_*\) the upper bound is
\[
 .254\sqrt{(1.035+\sqrt{1.035(1.086)})
 [ .790+.254^2\sqrt{1.035(1.086)}+
       2(.254)\sqrt{.001(2.124)(.395)}]}<.345.
\]

### 4. The sign of the cubic term retains an eigenvalue

Take \(F=C^\circ/|C^\circ|\), with extreme eigenvalues \(R,-P\), so \(R^2+P^2\le1\). Both \(D_A,D_N\succeq0\) have trace at most
\([2(.254)(1.015)+.25]D_*<.766D_*\). But bounding the two costs independently is wasteful: the upper eigenvector of F also sees a definite curvature charge in \(D_A\).

In detail, let \(V=E W^2\). Since \(U\succeq-aI\), the exact expansion
\[
 D_A=(4a-b)(C^2+V)+2C^3+2(CV+VC)+2E W U W
\]
implies
\[
 (F+PI):D_A\ge (4a-b-2|C|)(F+PI):C^2.
\]
In fact \(F+PI\succeq0\) commutes with C; on the V terms the remaining coefficient is at least \(2a-b-4|C|>0\). The right side is at least
\[
 .65(R+P)(R|C^\circ|-D_*/(17a))^2
 \ \ge\ (R+P)D_*(.392 R^2-.011R)
\]
by §2. Pair (183.1) with F, moving \(-\Lambda C\) from its first term to the left. Hence
\[
 a(2a-b)|C^\circ|
 \le D_*\{.345+.038+(.766-.392R^2+.011R)(R+P)\}.
\]
The last product is bounded by .954: use \(R+P\le 1.092+.564R\) by the tangent bound on \(\sqrt{1-R^2}\) at .4, then drop the negative cubic; the quadratic is at most
\(.836472+.444036^2/[4(.42186)]<.954\).
This is impossible, since \(.242(.230)\sqrt{.604/.001}>1.36>.345+.038+.954\).
The resulting mean support separation does not replace the global comparison away from this neighborhood.