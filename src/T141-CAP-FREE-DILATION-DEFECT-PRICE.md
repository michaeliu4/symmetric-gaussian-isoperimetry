# T141. A cap-free relative price of the dilation defect at paired hazard knots

**Scope.** Work at a hypothetical T133 positive hazard-knot maximum, with a smooth compact convex centrally symmetric ordinarily stable essential core, \(0<b\le .065,\ H=u-b\), and use V96. We make **no pointwise spectral hypothesis**. This is an integrated support-price result, not a complete perimeter comparison. In particular, retaining the signed-tube angular gains in the presence of the other Simons and radial costs remains a separate requirement.

Write \(A=d\nu,\ s=|A|,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ V=\operatorname{tr}\alpha^4-x^2,\ q=s^2,\ G=s^4V,\ K=|\nabla A|^2-|\nabla s|^2\), extending A by zero on the normal when forming ambient matrices. Let \(S(x)^2+bxS(x)=1,\ S(x)>0,\ \mathcal D=(s+1)(s-S(x))^2,\ H_0=E(s+1)(s-1)^2\). Use E for Gaussian perimeter probability. Put \(B=b/Eu,\ \Lambda=1-Eq-B\).

Let \(h=(x-.066)_+\). For \(\theta\ge0\) put
\[
 {\cal B}_\theta(s)=
 \begin{cases}(2/(1+s^2))^{5/2}&s\le1,\\
 s^{-5}\exp(\theta(1-s^{-2}))&s\ge1.\end{cases}
\]
Take the following table, using each row from just beyond the preceding endpoint up to and including X. Write \(W=w\mathcal B_\theta(s)\), **except** in the first row for \(s>2\) take \(W=.65s^{-5}\). Columns j and e are proof parameters.
\[
\begin{array}{c|rrrrr}
 X&w&\theta&c&j&e\\\hline
 .10&.720&1.14&.20&0&0\\
 .15&.698&1.08&.10&.014&.012\\
 .20&.655&.80&.10&.090&0\\
 .25&.460&0&.10&.164&.055\\
 .30&.420&0&.10&.215&0\\
 .40&.340&0&.10&.273&0\\
 .50&.260&0&.10&.368&0\\
 1&0&0&.10&.456&*
\end{array}
\]
Then
\[
 \boxed{\quad .49^2\,\Lambda\le .98\,E\left[(W+.012)G+.006K+.003\mathcal D+
         c h^2+.02(s-1)_+^4\right].\quad}                              \tag{141.1}
\]
This is a replacement for V98, not an additional expenditure. In particular one may simply truncate the table after any row if the corresponding angle aperture has been imposed.

## 1. Sources of the angular prices

On \(x\le .10\) the discrete-interpolation W price is that of R166, with \(c h^2\) available from T139. For \(.10<x\le.20\) the W price is T140, relative to the **real-angle** kernel \(Y_x\). For \(.20<x\le.50\) one also has \(4(Y_x-Y_\alpha)\ge WG\) with the table above. Here only T140's first inequality and arithmetic-geometric means are needed, not its entropy polynomial.

Indeed take \(\omega=1\) in the proof of T140 and use the notation there. For \(0\le z<1/x\), by arithmetic-geometric means the integrand \(\mathcal H\) there is at least
\[
 \frac{.998\exp[-D(z)]}
 {\sqrt{1+\ell\max\{2+2p^2+4py,(1+p)^2(1+y)\}+\ell^2}},\quad
 D(z)=\frac{-\log(1-x^2z^2)-x^2z^2}{2x^2}.
\]
Indeed the exponent T disappears from the product, \(B_+ B_-\le1,\ B_++B_-\) is one of the two displayed terms, and \(\exp(-\xi)\ge.998\). Bound \(p\le .8 X z,\ y\le .8 X^{1/3}z,\ \ell\le(X^{4/3}-X^2)z^4/4,\ D(z)\le D_X(z)\) by monotonicity on the indicated range. Below \(s=1\), rescale z by \(\sqrt{2/(1+s^{-2})}\le1\) as in T140; above \(s=1\) discard the favorable extra exponential. It remains to integrate this decreasing lower bound against \(d\mu=2z^4 e^{-z^2}dz/\Gamma(5/2)\), with a multiplier \(C\Gamma(5/2)>.744\). At right endpoints \(1,1.25,1.5,1.75,2\) the elementary lower bounds in the four rows starting at \(X=.25\) are
\[
 \begin{pmatrix}
 .953&.888&.776&.624&.454\\
 .940&.855&.714&.532&.344\\
 .909&.779&.578&.344&.143\\
 .873&.690&.419&.141&0
 \end{pmatrix}.
\]
The zero means discard that interval. For instance use \(\exp(-D_X)=e^{z^2/2}(1-X^2 z^2)^{1/(2X^2)}\), lower Taylor sum through power 20 in the exponential, and upper cube roots .629961, .669433, .736807, .793701. By T140's moment series, the five interval masses exceed .150, .168, .200, .185, .138. This proves the stated W values.

Above .50 the table asks for no angular rebate; comparison against the neighboring **integer** nodes is available by T137. For the heights \(ch^2\) outside the first row the corresponding comparison is to be made separately (e.g. R168); those heights are not part of the proof of the W prices. The matrix inequality (141.1) itself does not assume any of the angular kernel comparisons.

## 2. Directional concentration

Write \(m=Es,\ Q=Eq,\ M=EA,\ Z=EA^2=Eq\nu\nu^\top,\ D=M-bZ\). We use V96:
\[
 \begin{gathered}
 m>.994,\quad .9948<Q\le1,\quad H_0<.006803,\quad EK<.003017,\quad EG\le.62 EK,\\
 \sqrt{Eqx^2}<.0975,\quad E s^3x<.078,\quad
 \|Z\|_{\rm op}<.07,\quad Z\preceq.385 M,\quad D\succeq .482b I .
 \end{gathered}
\]
Take any constant ambient matrix L of Frobenius norm one satisfying \(L:D=0\); symmetry is not required. Put
\[
 t=\operatorname{tr}(LDL^\top)/(.482 b)\ge1,\quad
 y=L:\alpha,\quad d=L:\nu\nu^\top,\qquad
 E q d^2\le\operatorname{tr}(LZL^\top)\le.01238\,t .
\]
By V88–90, \(\Lambda\le \sup_L (L:Z)^2/(.482 t)\), where a zero functional gives a zero supremum.

The even ground-state test from V95 for any scalar or matrix field Y with \(EsY=0\) states
\[
 2Eq|Y|^2\le E q|\nabla Y|^2+E(bs^3x-K)|Y|^2 .
\]
It follows, using either \(s^3\le1.25q+(s+1)(s-1)^2\) or its variant with \(\mathcal D\), that
\[
 1.918 E q|Y|^2\le E q|\nabla Y|^2+.065\,\||Y|^2\|_\infty
              \min(H_0,E\mathcal D).                                \tag{141.2}
\]
Use \(W_0=\alpha+x\nu\nu^\top,\ C_0=EsW_0/m\). Its corrected ambient derivative satisfies \(q|\nabla W_0|^2=K+2G+q|\nabla x|^2\), \(q|\nabla x|^2\le9V K\le(4/3)K\). Both \(W_0,C_0\) are positive semidefinite, and
\(\|C_0\|_F^2\le1+Es x^2/m<1.02\) by \(Es x^2\le\sqrt{Eqx^2}\sqrt{Ex^2}\), \(\sqrt{Ex^2}\le.0975+\sqrt{H_0}\). Also
\[
 \|C_0\|_{\rm op}\le
 (\sqrt{.07}+.0975\sqrt{.07/(1-.385b)})/.994<.294
\]
since \(M^2\preceq Z\) and T125 gives \(E\nu\nu^\top\preceq Z/(1-.385 b)\).
Thus (141.2) yields
\[
 E q|W_0-C_0|^2\le
 [(7/3+1.24)\cdot.003017+.065\cdot3.02\cdot.006803]/1.918<.00632 .
\]
For \(e_L=L:C_0\), \(|e_L|\le(.065\sqrt{.07}+.0975\sqrt{.07/(1-.385b)})/.994\) since \(L:M=b L:Z\) and \(|Z|_F^2\le Q\|Z\|_{\rm op}\). Hence \(|L:W_0-e_L|^2\le(\sqrt2+|e_L|)^2<2.14\). Using 2.14 instead of 3.02 in the same estimate gives \(Eq(L:W_0-e_L)^2<.00612\).

Projecting on the right by \(\Pi=I-\nu\nu^\top\) gives
\[
 y-e_L=L:(W_0-C_0)\Pi-L:C_0\nu\nu^\top,\quad
 \|s(y-e_L)\|_2\le\sqrt{.00632}+.294\sqrt{.01238\,t}.
\]
For \(r=\|sy\|_2/\sqrt t\), we have \(|E q y|\le .065\sqrt{.01238\,t}+\sqrt{H_0}\,r\sqrt t\) by \(E s y=b L:Z\). Consequently
\[
 r^2\le(\sqrt{.00632}+.294\sqrt{.01238})^2+
       (.065\sqrt{.01238}+\sqrt{.006803}\,r)^2/.9948,
 \qquad E qy^2\le.013\,t.                                            \tag{141.3}
\]
The last step follows by substitution of \(\sqrt{.013}\) in the quadratic.

A useful angular distance is
\[
 j(x)=\arcsin(\min(x,.50)^{1/3}),\qquad J=(j(x)-.46)_+ .
\]
The function j is concave and nondecreasing (\(x^{2/3}\le2/3\) on its nonconstant piece), \(0\le j\le.917\), and \(q|\nabla j|^2\le K\) precisely because \(V\le x^{4/3}-x^2\). Also \(E qx/Q\le(.078+.0975\sqrt{.006803/2})/.9948\) by retaining only \(s<1\) in \(E qx(1-s)\). Hence \(E qj/Q\le.46\) by Jensen. Apply (141.2) to \(j-Esj/m\) and use the best q-weighted center:
\[
 E qJ^2\le [ .003017+.065\cdot.92^2\cdot.006803]/1.918<.00178 .        \tag{141.4}
\]
For each row of the table J is at least its listed j, by evaluating the left endpoint (for example use the alternating sine expansion).

## 3. A directional reset

Let \(\chi=\min(x,.066),\ h=x-\chi,\ \tau=E q\chi/m\in[0,.067]\). This last scalar is **not** \(E qx/m\). Write \(\Gamma=A^2-sx A\). The exact identity is
\[
 \begin{split}
 (1-b\tau)L:Z
 &= E\left[\Gamma:L+qh\{y-(\chi-\tau/s)d\}\right]\\
 &\qquad +E\left[s(s\chi-\tau)\{L:W_0-e_L-\chi d\}\right].
 \end{split}                                                          \tag{141.5}
\]
Indeed \(E s(s\chi-\tau)=0\) and \(L:W_0=y+xd\), so the two new d terms cancel, leaving the desired identity by \(L:M=b L:Z\).

For any scalar \(g\) let \(N_g=Eq(g-Esg/m)^2\). Then (141.2) gives
\[
 N_\chi\le(.201 E K+.065\cdot.066^2 E\mathcal D)/1.918,\qquad
 N_x\le((4/3)E K+.065 E\mathcal D)/1.918 .
\]
Indeed \(9V\le9(.066^{4/3}-.066^2)<.201\) while the clip is active. Since \(|S'|\le b/2,\ S>.968\), splitting at \(s=.5\) gives
\[
 \sqrt{\operatorname{Var}s}
 \le\sqrt{E\mathcal D}+.0325(2\sqrt{N_x}+2.14\sqrt{E\mathcal D}).
\]
For the second term use \(\sqrt{\operatorname{Var}x}\le\|x-Esx/m\|_2\), multiplying by \(2s\) above .5 and by \(2.14|s-S|\) below it. Thus
\[
 \|s\chi-\tau\|_2\le\frac{\sqrt Q}m\sqrt{\operatorname{Var}(s\chi)}
 \le\frac{\sqrt{N_\chi}+.066\sqrt{\operatorname{Var}s}}{.994}
 \le .331\sqrt{EK}+.085\sqrt{E\mathcal D}.
\]
The first inequality follows from Cauchy on \(\operatorname{Cov}(s,s\chi)\). The companion factor in the second line of (141.5) satisfies
\[
 \|s(L:W_0-e_L-\chi d)\|_2\le
 \sqrt{.00612}+.066\sqrt{.01238t}\le\sqrt{.0074\,t}.
\]

## 4. Price of the high-angle part

Write
\[
 D_*=1.38+1.85(q-1)+8.1(s-1)^2(s+1)+65 q J^2,\quad
 \mathscr R=D_*+40G+13 q y^2,\quad
 \mathscr T=(W+.012)G+c h^2+.02(s-1)_+^4 .
\]
We claim pointwise
\[
 \left|\Gamma:L+q h\{y-(\chi-\tau/s)d\}\right|^2
                              \le\mathscr R\,\mathscr T .             \tag{141.6}
\]
In fact \(\Gamma/\sqrt G,\alpha,\nu\nu^\top\) are three orthonormal matrix directions, omitting the first at \(G=0\). Apply Cauchy in those directions, giving the middle direction the extra price \(13q\) and the others the common price \(D_*+40G\). The other factor in that bound is at most
\[
 G/(D_*+40G)+h^2 F,\qquad
 F=\frac{q^2}{D_*+13q}+\frac{.0045 q\max(q,1)}{D_*},
\]
since \(s^2(\chi-\tau/s)^2\le .0045\max(q,1)\). It remains to note
\[
 \sup_{g\ge0}\big(g/(D_*+40g)-(W+.012)g\big)
    =\frac{(1-\sqrt{D_*(W+.012)})_+^2}{40}.
\]
The following one-variable signs suffice:
\[
 D_*>0,\quad D_*(W+.012)\ge(1-e)^2,\qquad
 40[(c-F)h^2+.02(s-1)_+^4]\ge e^2 .                                 \tag{141.7}
\]
Take e as in the table. In the last row use e equal to .75, .68, .58, .47, .40 respectively on intervals cut at \(.75,1,1.25,1.5\).

Here are exact short polynomial details for checking (141.7). Replace J by its row lower j to form the cubic \(d_0=1.38+1.85(q-1)+8.1(s-1)^2(s+1)+65qj^2\); write \(d_1=d_0+13q\). Use \(W\ge wN/P\) with
\[
 (N,P)=
 \begin{cases}
 (16,(1+q)^2(3+q)),&s\le1,\\
 (q^2+\theta q(q-1)+\theta^2(q-1)^2/2,s^9),&s\ge1.
 \end{cases}
\]
This uses \(\sqrt{1+s^2}\le(3+q)/(2\sqrt2)\) and the first three exponential terms. In the first row above 2 replace \(wN\) by .65 and P by \(s^5\). Check the two polynomials
\[
 \begin{gathered}
 [ .012P+wN]d_0-(1-e)^2 P,\\
 [40c h^2+.80(s-1)_+^4-e^2]d_0d_1
       -40 h^2 q [q d_0+.0045\max(q,1)d_1]
 \end{gathered}
\]
for nonnegativity at the two h endpoints in each row (the second is affine in \(h^2\)). The first polynomial already forces \(d_0>0\). For reproduction, use degree 16 Bernstein coefficients on the intervals cut by \(0,.5,.75,1,1.25,1.5,1.75,2\); on the final ray use ordinary powers of \(s-2\). The per-row coefficient lower bounds in the two columns are
\[
 \begin{pmatrix}
 .010&0\\ .012&.018\\ .097&.121\\ .097&.325\\ .097&2.98\\
 .097&6.33\\ .097&16.53\\ .0023&6.40
 \end{pmatrix}.
\]
Here the Bernstein entry i for coefficients \(a_j\) of \(t^j\) after mapping the given interval to \(0\le t\le1\) is \(\sum_{j=0}^i a_j\binom ij/\binom{16}j\). These signs involve no search over spectral patterns or ambient dimensions.

## 5. Integration

Use (141.3), (141.4) and \(t\ge1,\ Q\le1\):
\[
 (E\mathscr R)/t\le
 1.38+8.1\cdot.006803+65\cdot.00178+40\cdot.62\cdot.003017+13\cdot.013 .
\]
Insert (141.6) and §3 in (141.5), apply Cauchy on the three square-root terms, and take the V88 supremum. The final coefficient in (141.1) is bounded above by
\[
 \frac{.49^2}{.482(1-.065\cdot.067)^2}
 \left[1.38+8.1\cdot.006803+65\cdot.00178+40\cdot.62\cdot.003017+13\cdot.013
      +.0074\left(\frac{.331^2}{.006}+\frac{.085^2}{.003}\right)\right]<.980 .
\]
The estimate remains integrated: it does not force a pointwise angular cap or replace the remaining radial derivative and clipping arguments. In particular no unrestricted off-half value follows from (141.1) by itself.