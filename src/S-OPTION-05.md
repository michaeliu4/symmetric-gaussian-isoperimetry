# S-OPTION-05. The weak-axis square

This optional simplification replaces the last part of T245 §4 only. It isolates one ordinary even test, and shows why the obstruction is a square of a slope mismatch. It requires no odd spectral gap, no spare line, and not even a derivative estimate for the weak residuals. T245 §§1–3 and its construction of the weak axes are separate. The bound below is effective as an inequality, **not** an effective pressure cutoff.

## 1. Statement and the centered square

Use the notation of T245; in particular \(B=ab\), **not** \(b/a\). On a smooth compact convex symmetric stationary core let
\[
 \mathscr L=-\Delta+X\cdot\nabla,\quad X=\Pi Y,\quad H=u-b,\quad
 p=au=1+P,\quad a=1/Eu,\quad q=|A|^2,\quad Q=Eq,\quad
 L=a^2(|Y|^2-E|Y|^2),\quad Z_*=P-L/4 .
\]
Suppose \(\mathcal Q(g)=E g(\mathscr L-1-q)g\ge0\) for centered even g. Then there is **no** sequence with
\[
 b\downarrow0,\quad a/b\longrightarrow y_0\in(1/2,\infty),\quad Q\to1,\quad
 v=EP^2=o(b^2),\qquad E Z_*^2=o(\ell b^4),                       \tag{1}
\]
and an orthonormal family of \(\ell\ge1\) axes satisfying
\[
              E\sum_i(\nu_i-bY_i/2)^2=o(\ell b^2).                \tag{2}
\]
The number of axes may vary arbitrarily. In particular (245.9)–(245.11) and the **first**, zero-order part of (245.12) supply (1)–(2) with \(y_0=1\).

Hereafter suppress the axis index in single-axis formulas. Set
\[
 r=Y_i,\quad n=\nu_i,\quad f=n-br/2,\quad
 \sigma=Er^2,\quad F=r^2-\sigma,\quad V=EF^2,\quad
 \mu=EPF,\quad \gamma=Epr^2=\sigma+\mu,\quad h=F-\mu.
\]
Write \(c_b=1-b^2/4,\ c=1-B/4,\ t=a-b/2\). The basic observation is the exact completed square
\[
 \mathscr L r^2=2c_b r^2+2 f^2-2,\qquad
 c_b\sigma=1-E f^2,\qquad
 c_bV=2\sigma-2E r^2 n^2-E F f^2.                               \tag{3}
\]
These follow from \(\mathscr L r=r-bn,\ |\nabla r|^2=1-n^2\), testing with 1 and F. Thus a weak direction carries a quadratic mode at frequency \(2c_b\), up to the square of the regression error. The test speed is the even, centered \(ph\).

Since \((\mathscr L-1-q)p=B-2p\), ground-state expansion gives \(\mathcal Q(ph)=E p^2 K+B E p h^2\) for \(K=4r^2(1-n^2)-2h^2\). Expanding and using (3),
\[
 \begin{split}
 \mathcal Q(ph)={}&(B-b^2/2)V+2E F f^2+(6-B)\mu^2\\
 &+ E P U - 8 E P r^2 n^2 + E P^2 K,\qquad
 U=8r^2-(4-B)F^2.                                                \tag{4}
 \end{split}
\]
Indeed \(E K=-b^2V/2+2E F f^2-2\mu^2\) and \(E p h^2=V-\mu^2+E P F^2\).

## 2. One radial differentiation, not separate fourth-moment expansions

Put \(G=r[4-(4-B)F]\), so \(\nabla U=4G\nabla r\). By \(\mathscr L L=2(L-BP)\), \(\nabla L=2a^2 X\) and \(a X_i=t r-f-Pn\),
\[
 c E P U=E Z_* U+a^2 E X_iG
           =E Z_* U+4at(\sigma-cV)-a E(f+Pn)G .
\]
Inserting into (4) gives the exact identity
\[
 \boxed{\begin{split}
 \mathcal Q(ph)={}&-2t^2 V+2at(2\sigma/c-V)
                  +2E F f^2+(6-B)\mu^2\\
 &+c^{-1}E[Z_* U-a(f+Pn)G]-8E P r^2 n^2+E P^2 K .
 \end{split}}                                                   \tag{5}
\]
In particular an exact negative square survives before taking limits. The correction in its first line is small by the same original square (3), since
\[
 2\sigma/c-V=(2E r^2 n^2+E F f^2)/c_b
                         +(B-b^2)\sigma/(2cc_b).                 \tag{6}
\]
One must not insert \(P=L/4+Z_*\) in the whole of (4) and then differentiate n: the splitting isolates the polynomial U, and the remaining adverse normal term costs only the negative part of P.

For a finite version suppose \(b/2\le a,\ B<4,\ 0<b<2\). Write
\[
 \begin{gathered}
 \mathcal V=\sum V_i,\quad \mathcal G=E\sum G_i^2,\quad
 \mathcal M=E\sum r_i^2 n_i^2,\quad \mathcal E=E\sum (1+r_i^2) f_i^2,\\
 C=\max(1,\max_i\sigma_i),\qquad \gamma_+=\max_i\gamma_i,\quad
 S_4=\sum r_i^4 .
 \end{gathered}
\]
Summing (5) gives the necessary inequality
\[
\begin{split}
2t^2\mathcal V\ \le{}&
  \frac{2at}{c_b}(2\mathcal M+C\mathcal E)
  +\frac{at(B-b^2)_+}{cc_b}\sum\sigma_i
  +(2C+16)\mathcal E+6v\mathcal V\\
 &+\frac{\sqrt{\mathcal G}}{c}
       \left[4\sqrt{E Z_*^2}+a(\sqrt{\mathcal E}+\sqrt v)\right]
   +4b^2\sqrt{v E S_4^2}+(2+4\gamma_+)\ell v.                   \tag{7}
\end{split}
\]
Indeed \(\sum\mu_i^2\le v\mathcal V\), \(K_i\le2+4\gamma_i\), and \(\sum n_i^2\le1\). The negative part of P is at most 1, so
\[
 -8E P\sum r_i^2 n_i^2\le16E\sum r_i^2 f_i^2+4 b^2 E|P| S_4.
\]
Finally \(E Z_*=0\); ordinary centered even stability and orthonormality give
\(\operatorname{Var}\sum U_i\le E|\nabla\sum U_i|^2\le16\mathcal G\).
This last joint estimate is important when \(\ell\) tends to infinity.

## 3. Why no derivative control is required

All fixed moments of r are uniformly bounded: test \(\mathscr Lr=r-bn\) with \(r^{j-1}\) for even j and use Hölder. Hence \(\mathcal G=O(\ell),\ E S_4^2=O(\ell^2)\) and the two maxima are bounded. By (2)–(3), \(\sum\sigma_i\sim\ell,\ \sigma_i\le c_b^{-1}\), and
\(E\sum n_i^2\sim\ell b^2/4\). For each axis put \(F_0=E rn,\ N_0=E n^2\). The ordinary centered test on \(rn-F_0\) gives
\[
 E(r^2 n^2+n^4)\le N_0+(3-Q)F_0^2-2bF_0N_0 .
\]
This is the scalar R27 step, directly from \(\mathscr Ln=qn,\ E qrn=F_0-bN_0\). Since \(F_0^2\le\sigma N_0\) and \(|F_0|=O(1)\), summing gives \(\mathcal M\le(3/4+o(1))\ell b^2\). On the other hand testing with \(r^3\) gives
\[
 E S_4=3\sum\sigma_i-3\mathcal M+b E\sum r_i^3 n_i=(3+o(1))\ell .
\]
Consequently
\[
 E\sum r_i^2 f_i^2=\mathcal M-\frac{b^2}{4} E S_4
                       - b E\sum r_i^3 f_i=o(\ell b^2)
\]
by nonnegativity, (2) and the sixth moments. This proves \(\mathcal E=o(\ell b^2)\) without using \(\nabla f_i\). Equation (3) gives \(\mathcal V\sim 2\ell\). Now every term on the right of (7) is \(o(\ell b^2)\) by (1), whereas its left side is asymptotic to \(4(y_0-1/2)^2\ell b^2\). This proves the claim. Neither a count of principal curvatures nor an integer model-rank identification enters the argument.
