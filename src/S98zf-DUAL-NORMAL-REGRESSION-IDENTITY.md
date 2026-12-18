# S98zf. A dual residual identity and its second and fourth moments

Use a compact smooth Gaussian stationary hypersurface \(H=u-b\), \(A=\nabla\nu,\ \Pi=I-\nu\nu^\top,\ u=x\cdot\nu,\ q=\operatorname{tr}A^2,\ U=Eu>0,\ a=1/U,\ e=A-a\Pi,\ D=E|e|^2,\ \epsilon=\sqrt D,\ \Lambda=1-Eq-ab\). E is Gaussian surface probability. The identity below does not require stability or curvature signs.

## 1. Regression on the displacement rather than on the curvature

Let \(C=aI+L\) for any constant symmetric L, and write
\[
 T=Ex\nu^\top=EA+bN,\quad N=E\nu\nu^\top,\quad
 Y=\nu-Cx,\quad K=EY\nu^\top=N-CT,\quad
 g=\nu\cdot Y,\quad f=\Pi Y,\quad P=\Pi L\nu,\quad v=\nu^\top L\nu.
\]
Then
\[
 \begin{aligned}
 E|\nabla Y|^2-E|Y|^2
   &= b\,\operatorname{tr}(TL^2)+2b L:K-\Lambda\\
   &= E\big[|P|^2-|Af|^2+b f\cdot P+(q-1)g^2\big].
 \end{aligned}                                                    \tag{zf.1}
\]
Derivatives of ambient fields are entrywise, of intrinsic fields covariant. The first identity follows by expansion, using \(Exx^\top=I-N+bT\). For the second put \(F=-x^\top Cx/2\). Then \(f=\nabla F,\ \nabla g=Af-P,\ \mathscr D F=-2F+v+bg+\mathrm{const}\). The drift is \(\mathscr D=\Delta_\Sigma-x^\top_{\rm tan}\cdot\nabla\). With \({\rm Ric}_\gamma=I-bA-A^2\), integrated Bochner gives
\[
 E|\nabla f|^2-E|f|^2=E\big[|Af|^2-2Af\cdot P+b f\cdot P\big].
\]
Now \(|\nabla Y|^2=|\nabla f+gA|^2+|P|^2\). The cross gives \(E(g A:\nabla f)=-E Af\cdot\nabla g\) by Codazzi and \(\operatorname{div}_\gamma A=0\). This proves (zf.1).

Consequently
\[
 \begin{split}
 \Lambda+|(C-bI/2)L|^2={}&(b^2/4)|L|^2
    +(b-a)\operatorname{tr}N(bI-C)L^2+K:(bL-L^2)\\
    &+E[v^2+b g v+|Af|^2+(1-q)g^2].                             \tag{zf.2}
 \end{split}
\]
Indeed \(E f\cdot P=L:K-Egv,\ E|P|^2=\operatorname{tr}(NL^2)-Ev^2\). In (zf.2) **take \(L=Ee\)** so that \(C=EA+aN,\ T=C+(b-a)N\); before this choice is made replace \((b-a)N\) in the first line by \(T-C\). In particular the error is one-sided without estimating high powers of q.

## 2. Quantitative example under R152

From now on use R152's hypotheses, \(a\le .01\), and its moment conclusion. Thus \(B=bU\in[1,1.011]\), \(S=E|x-U\nu|^2=d+B-U^2\in(0,.62]\), \(d=\dim\Sigma\), with \(R=|x-U\nu|^2,\ h=u-U,\ \ell=|x|^2-E|x|^2\). We assume convexity, central symmetry, ordinary even stability, and spare-line odd stability. Write \(\mu=|Y|\) and take \(L=Ee\). Then
\[
 \boxed{\quad E\mu^4\le294 a^2D^2,\qquad
  \Lambda+|(C-bI/2)L|^2\le (b^2/4+730 a^4)D.\quad}                \tag{zf.3}
\]
In particular \(\Lambda<.329a^2D\). This is a quantitative example of the identity, not a new rank-exclusion claim. All constants below use only R152 §§1–3, S98ze's clipping method and T134's centered matrix bound (134.2) under the positive inverses verified below.

### Inputs

We have \(D+\Lambda=a^2S,\ V=Eh^2\le\Lambda/(2a^2)\), \(\epsilon\le .788a\) and
\[
 \|C\|\le1.79a,\quad \|N\|\le3.21a^2,\quad EA\succeq.499aI,\quad
 EA^2=C^2+D_e-a^2N\preceq3.05a C,\qquad D_e=E(e-L)^2.
\]
Here \(\|\cdot\|\) on matrices is operator norm, plain bars Frobenius. These follow as in S98ze §1: use \(\|Exx^\top\|\le1+b(1.79a+b)\), hence \(a(\sqrt{\|Exx^\top\|}+\sqrt S)\) bounds \(\|\nu\cdot v_0\|_2\) for unit \(v_0\), and apply R27 with \(1-Eq\le1.631 a^2\). Thus \(EA-b EA^2\succeq.999 C\). If \(D=0\), the shape equation forces a sphere and \(S=0\), excluded.

For \(F_*=EA^2-a EA=CL+D_e\),
\(\operatorname{tr}F_* C^{-1} F_*\le1.79aD\).
Indeed \(D_e^2\preceq(\operatorname{tr}D_e)D_e\); in each eigendirection of C with eigenvalue \(a t\) we have \((\operatorname{tr}D_e)/a^2\le.62-(t-1)^2\), whence \(2(t-1)+(\operatorname{tr}D_e)/(a^2t)\le t\). This bounds the sum of the cross and quadratic terms in \(D_e\) by \(1.79a\operatorname{tr}D_e\); the other part is \(\operatorname{tr}CL^2\). Applying (134.2), whose proof only uses the ordinary odd comparison (144.1) and these positive inverses, gives
\[
 \Lambda\le1.82a^2D,\quad V\le.91D,\qquad \operatorname{tr} D_e\le11a^2D.       \tag{zf.4}
\]
For clarity on the last bound, use S98ze §3 independently with its parameter \(g_*=\sqrt{\Lambda/(a^2D)}\le1.35\), not the function g here. For its normalized \(z=s_1/(a\epsilon),\ y=\operatorname{sd}(w)/(a\epsilon)\) one has
\[
 y\le (z+.011)/\sqrt2,\quad
 z^2\le1.011[1+.0001 y^2+1.001(.789+.0135 z+.0191 y)].
\]
Here \(1/d\le1.001a^2,\ H/d-a=(h-aS)/d\). Thus \(z\le1.37,\ y\le.98\), by the positive root. With \(\|(1-q)_+\|_2\le3.2a^2\) the clipped tensor in S98ze has intrinsic mean derivative square at most \((1.37^2+.0135\cdot1.37+.032\cdot.98)a^2D<1.93a^2D\). Its additional ambient cost is at most \(2D(\sqrt{Q/d}+\epsilon)^2<6.42a^2D\) by R144 §2, \(Q=Eq\). Thus its ambient standard deviation is at most \(2.07a\epsilon\) by \(2\sigma^2\le1.93+6.42+.064\sigma\). Unclipping adds at most \(.98a\epsilon\) in norm. The centered scalar trace part and cross terms divided by \(a^2D\) are respectively at most .92 and .05 by the last paragraph of S98ze §3, giving (zf.4).

Now \(\nabla Y=(e-L)\Pi\), so \(\Gamma=E|\nabla Y|^2\le11a^2D\). By (144.1) and \(b\|T^{-1}\|\le2.02\), \(W=E\mu^2\le\Gamma+2.02\|N\|W\), and by spare-line stability \(E q\mu^2\le\Gamma\). Hence
\[
 W\le11.1a^2 D,\qquad |K|\le14.6a^3\epsilon .                   \tag{zf.5}
\]
Indeed by integrating \(\nabla Y\), \(E Yx^\top=L N+bK\), so \(K=EYY^\top+(LN+bK)C\). Use (zf.4)–(zf.5), including \(W\le11.1a^2D\), to bound K. Here the notation (144.1) refers to Rank R144 §1.

### The fourth-moment estimate

Define \(j=g-\mu^2/2=(1-|Cx|^2)/2,\ Z=\nabla Y,\ \zeta^2=E\mu^2 |Z|^2\). Centered stability on \(\mu^2\) gives
\[
 E\mu^4\le4\zeta^2+W^2,\qquad
 2E\mu^2|\nabla\mu|^2\ge\tfrac12 E(1+q)\mu^4-W E q\mu^2-(1-Q)W^2/2 .
\]
Using \((\mathscr D+1)Y=(1-q)\nu-bC\nu\), test against \(\mu^2Y\). With \(\omega=q-1-|Z|^2\) this gives
\[
 \tfrac12\zeta^2\le E\mu^2[j\omega+bY\cdot C\nu]+W\Gamma+(1-Q)W^2/2,
\]
since the coefficient of \(|Z|^2\) remaining on the left is \(1-j\ge1/2\). The useful cancellation is
\[
 \omega+ab=2ah+2L:Z-\operatorname{tr} D_e-\Lambda-|L\nu|^2
 =-2j-\beta,\qquad
 \beta=a^2R+x^\top(C^2-a^2I)x-2L:Z+\operatorname{tr}D_e+\Lambda+|L\nu|^2 .
\]
Indeed \(2ah=a^2(|x|^2-U^2-R)\) and \(e-L=Z-L\nu\nu^\top\). Completing the square gives
\[
  \tfrac12\zeta^2\le \tfrac18\|\mu\beta\|_2^2+
       (ab/2)E\mu^4+b\epsilon\sqrt{W E\mu^4}+W\Gamma+(1-Q)W^2/2 .      \tag{zf.6}
\]

We record the minor moment arithmetic for (zf.6). For each unit direction, \(x_i\) has norms of orders 4,6,12 at most \(1.33,1.59,2.18\) by \(E x_i^{2j}\le(2j-1+b/2) E x_i^{2j-2}/(1-b/2)\), from the drift. These bounds also apply to \(|Lx|/\epsilon\). Thus R152 gives
\(\|\mu\|_6\le a\sqrt{\|R\|_3}+1.59\epsilon\le3.64\epsilon\).
For symmetric D' and \(p=3,4\), pairing the drift of \(t'=x^\top D'x\) with \(t'|t'|^{p-2}\) gives
\[
 \|t'\|_p\le|\operatorname{tr}D'|+\|\nu^\top D'\nu\|_p+
        (b+\sqrt{2(p-1)})\|D'x\|_p.
\]
Use \(\|\nu^\top D'\nu\|_p\le\|N\|^{1/p}|D'|\). At \(D'=C^2-a^2 I\) the trace has magnitude \(D+2\Lambda+\operatorname{tr} D_e\le1.002D,\ |D'|\le2.79a\epsilon\); hence \(\|t'\|_4\le10.4a\epsilon\).

Put \(\xi=\zeta/(aD)\), \(p_*=2\xi+.111\), so \(\|\mu^2\|_2\le p_* aD\). By triangle inequality,
\[
 \frac{\|\mu\beta\|_2}{aD}\le12.1+1.04\sqrt{p_*}+.0158\xi.
\]
Indeed \(a^2\|\mu R\|_2\le a^2(3.64\epsilon)(4.17 S)\le12aD\); the quadratic uses \(\|\mu\|_4\|t'\|_4\), and the last three scalar terms together cost less than \(.03 aD\). Divide (zf.6) by \(a^2D^2\) to obtain
\[
 \xi^2/2\le(12.1+1.04\sqrt{p_*}+.0158\xi)^2/8+
 .000051p_*^2+.034p_*+.0125.
\]
At \(\xi=8.5\) the right side is less than 35, and its ratio to \(\xi^2\) decreases thereafter. Thus \(\xi<8.5,\ p_*<17.111\), proving (zf.3)'s fourth moment.

### The dual pressure estimate

Use (zf.2). The terms after \((b^2/4)|L|^2\) have the following respective upper bounds in units \(a^4D\):

* The \(b-a\) and K terms together cost at most 27 by (zf.5), \(\|N\|\le3.21a^2,\ \|bI-C\|\le1.011a\) and \(\epsilon\le.788a\).
* For \(v=\nu^\top L\nu\), \(\|\nabla v\|_2=2\|A L\nu\|_2\le2(\sqrt\Gamma\,\epsilon+\|C\|\sqrt{\|N\|}\,\epsilon)\). Also \(|Ev|\le1.6a^2\epsilon\) by \(N=C^2+(b-a)CN+K\): use \(|\operatorname{tr}C^2 L|\le1.79aD\) by expanding \(-a^3 S+2a|L|^2+\operatorname{tr}L^3\). Thus ordinary stability gives \(Ev^2\le140 a^4D\), and \(b|E g v|\le40 a^4D\) by Cauchy.
* Since \(Af=A Y\), its norm obeys
\(\|Af\|_2\le\zeta+\|C\|\sqrt W\le(8.5\cdot.788+1.79\sqrt{11.1})a^2\epsilon\), giving cost at most 162.
* Finally \(1-q\le1.631 a^2+2a|h|\). R152 gives \(\|\ell\|_3\le2.50\sqrt S\) by interpolation and \(\|R-S\|_3\le4.18 S\) by expanding the cube and using \(ER^3\le72 S^3\). Thus \(\|h\|_3\le2.92\epsilon\). Since \(g=-ah-\nu^\top Lx\), use \(\nu^\top Lx=x^\top C Lx+Y^\top Lx\). The earlier quadratic bound at \(D'=CL\), \(p=3\), gives \(\|x^\top C Lx\|_3\le4.94a\epsilon\) since \(|\operatorname{tr}CL|=\Lambda+\operatorname{tr}D_e\). Also \(\|Y^\top Lx\|_3\le\|\mu\|_4\|Lx\|_{12}\le.72a\epsilon\). Thus \(\|g\|_3\le8.58a\epsilon\) and
\[
 E(1-q)g^2\le1.631a^2 W+2a\|h\|_3\|g\|_3^2
                  \le360a^4D.
\]
The sum is at most 729. Hence (zf.3) follows.

Only the identity (zf.1) and its algebraic rearrangement have no smallness threshold. The estimate (zf.3) does not by itself exclude a contact, and is not a claimed extension of any globally resolved pressure interval.