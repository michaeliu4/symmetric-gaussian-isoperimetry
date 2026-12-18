# S98zx. A lower bound on the excess rank from the signed Gauss projection

**Scope.** In the actual dimension-free positive maximizing T133 contact, if \(.15\le b\le.20\), then the essential rank n and the knot index k satisfy
\[
                             \boxed{\quad n>\tfrac54 k-3 .\quad}
\]
In particular \(n\ge k+4\) throughout this pressure interval. This is not exclusion of the full pressure strip or an assertion for fixed-ambient minimizers. It uses the small-defect result B129. It does **not** use any moving-frame estimate, including S98zw.

The idea is to price the two contributions to excess rank separately. Exterior damping bounds how far the inverse support can depart from the pressure. The signed Gauss pairing bounds how far the shape tensor must depart from the round shape of that **actual** inverse support. The two losses add, rather than compete.

## 1. A lower bound on the support-normal displacement

Use V117, R161 and V130 notation. Thus \(d=n-1,\ u=x\cdot\nu,\ a=1/Eu,\ y=a/b,\ B=ab,\ A=d\nu,\ \Pi=I-\nu\nu^\top,\ q=|A|^2,\ L=(1-Eq-ab)/b^2\). Write
\[
 T=E\operatorname{tr}A(A-a\Pi)^2/b,\qquad V_A=E|A-a\Pi|^2,\qquad
 D_*=V_A+b^2L=d a^2-1+B=a^2 E|x-\nu/a|^2 .
\]
Here \(E\) is normalized Gaussian boundary expectation; the last equality uses \(E|x|^2=d+b Eu\). Keep \(k\) for the knot index, writing \(\kappa=EK/b^2\) instead for V130's gradient quantity. Let \(R=T-\kappa,\ D=.62\kappa-EG/b^2\) where G and K are as in V117 (\(G=|A^2-s\chi A|^2,\ s=|A|,\ \chi=\operatorname{tr}(A/s)^3\)). In particular \(0\le R\le T,\ D\ge0\).

We claim
\[
               D_*\ \ge\ (1.53-2.40b-1.83b^2)T.                        \tag{zx.1}
\]
For the proof keep **both** the actual \(V_A\) and the actual \(EG\) in the Cauchy step of (117.3). As in (161.1), \(j\) is the support-centered form of \(s\chi\) divided by \(b^2\). We have
\[
 \begin{split}
 T &\le \sqrt{(.62\kappa-D)V_A}+b\sqrt{Lj}+BL,\\
 j &\le .477\kappa+2.575D+.258(L+\sqrt{LR/.96})+1.16R.
 \end{split}
\]
The first bound needs the signed, not absolute, projection of \(s\chi\) against \(q-p+B\) where \(p=au\), exactly as in V117 §1. The second is R161 §1 before using any rank restriction. By V130, \(L\le1.174T\), so
\[
 j\le .780 T+.683R+.286\sqrt{TR}+2.575D .
\]
Apply Young twice, with coefficients .4 and .408:
\[
 T\le .4D_*+.625(.62\kappa-D)+.408bL+bj/1.632+.60 b^2 L.
\]
Here \(B\le b^2\). The total D coefficient is negative since \(b\le .20\). The R terms satisfy
\[
 -(.3875-.683b/1.632)R+(.286b/1.632)\sqrt{TR}
 \le .0253 b^2 T
\]
by completing the square. Consequently
\[
 .4D_*\ge [\, .6125-(.408\cdot1.174+.780/1.632)b
                      -(.60\cdot1.174+.0253)b^2\,]T ,
\]
which proves (zx.1).

## 2. Keep the actual pressure in the damping charge

V130 gives \(T<.380\); B129 excludes \(T\le.080\). Keep the unrounded intermediate inequality of V130 §2,
\[
 {\cal R}:=b^{-2}E\sum_i\frac{\kappa_i^2(\kappa_i-a)^2}{1+\kappa_i}
 \le1.12T+1.512L+T^2,
\]
where the \(\kappa_i\) are the principal curvatures. By R159 (159.1),
\[
 T-b{\cal R}=W(1)/b<(1+b/.657)(1-y)-bL/.76 .
\]
Use \(L\le1.174T\) again, obtaining
\[
                  T[1-b(1.351+T)]<(1+b/.657)(1-y).
\]
The left side increases on \([0,.380]\) for these b. Thus
\[
        y<1-.080(1-1.431b)/(1+b/.657)<Y:=.927+.15b .                 \tag{zx.2}
\]
Indeed clearing the second inequality gives \(.004599-.04966336 b+.15b^2>0\), of negative discriminant.

## 3. Rank

By T133 and S98s, \(1<b\sqrt k\le1+.413/k\), so \(k\ge26\) and
\[
 k\le b^{-2}+.833
\]
since \(2\cdot.413+.413^2/26<.833\) and \(b^2 k>1\). Combine (zx.1) and (zx.2), using \(T>.080\), to obtain
\[
 d>\frac{1+.08(1.53-2.40b-1.83b^2)-b^2 Y}{b^2 Y^2}
    >\tfrac54 (b^{-2}+.833)-4.
\]
To see the second sign, clear \(b^2Y^2\). The numerator difference is
\[
 .04823875-.539625b+1.44101467875 b^2+.672828375 b^3+.066571875 b^4
 \ >\ .0482-.54b+1.54b^2>0
\]
by \(b\ge.15\) and the discriminant. This proves the claim. Since \(k\ge26\), it excludes \(n=k+1,k+2,k+3\) throughout, with further ranks excluded as k increases.
