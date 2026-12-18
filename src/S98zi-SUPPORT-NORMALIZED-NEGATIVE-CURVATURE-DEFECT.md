# S98zi. One extra power for the moving tangent frame

Under S98zh's bottom-rank T133 hypotheses (including \(b\le.17\)), keep all its notation. Put
\[
 m=H/(ad)=1+(F-S)/d,\qquad R=A/a-m\Pi,\quad K=R_-,\quad J=EK,
 \quad I_* = E|K-\Pi J\Pi|^2 .
\]
Negative and positive parts are spectral and nonnegative. Then, with \(t_i\) the ambient eigenvalues of J,
\[
 \boxed{\quad I_* +a^2 \sum_i(1-t_i)(2-2t_i-B)_+ t_i^2
       \le 2400 a^4 S,\qquad
    E|K-J|^2\le 4a^2 S .\quad}                                     \tag{zi.1}
\]
In particular the tangent projection improves the root-mean-square scale by one power of a. Uniformly in the stated range,
\[
 \sum_{t_i\le1/4}t_i^2=O(a^2 S),\qquad
                 t_i=1/2+O(a^2)\quad(t_i>1/4).
\]
The constants in (zi.1) are deliberately coarse. This is a structural necessary condition, not a moderate-pressure contact exclusion.

## 1. Elementary moments

Write \(R_+=P_0,\ w^2=|R|^2\le W_0\). We use \(d a^2\in[.9702,1]\), \(S<.62,\ v\le l/2\le1.65,\ B<1.03\). The bound on \(d a^2\) follows from (zh.1) and \(a\le.17\). Thus
\[
 E|K|^2\le S,\qquad E|P_0|^2\le101 a^2 S,\qquad
 E(\operatorname{tr}K)^2\le101 S.
\]
Indeed, (zh.10) and triangle inequality give the second since
\(\sqrt{2.3+21.1\cdot3.3}+\sqrt{(1.65+.62)/.9702}<\sqrt{101}\);
the traces agree by \(\operatorname{tr} R=0\).

Useful costs are
\[
 E(m-1)_+|K|^2\le5.59a^2 S,\quad
 E(m-1)^2|K|^2\le2.54a^2 S.                                       \tag{zi.2}
\]
The first uses \(E F_+ W_0/S=l-2v+H_-\le3.3+.06+.62\cdot3.3\), by (zh.3) and the F equation. For the second let \(D_x=|x-U\nu|^2=S+\ell-2F\). Then
\[
 ED_x^2\le S^2+4E W_0 D_x\le5S^2+\mathcal Q(\ell)/2\le5.1 S.
\]
This uses the unconditional R152 (152.3) identity \(EW_0D_x=(EW_0)S+\mathcal Q(F,\ell)-2\mathcal Q(F)\le S^2+\mathcal Q(\ell)/8\), \(|\nabla D_x|^2\le4 W_0D_x\), and ordinary stability. Multiplying \(\mathscr D\ell=-2\ell+2b h\) by \(\ell^3\) gives
\(E\ell^4=6E G\ell^2+bEh\ell^3\), so \(\|\ell\|_4^2\le6.5\sqrt{ED_x^2}\) by \(G,h^2\le D_x\) and \(b\le .17\). Thus \(E\ell^4\le220 S,\ E|\ell|^3\le21.1S\). Since \(K\preceq mI\) tangentially and \((F-S)_+\le\ell_+/2\), (zi.2) follows from
\[
 E(m-1)^2 |K|^2\le d^{-1}E(F-S)^2m^2
 \le d^{-1} S\left[1.65+.62+\frac{21.1}{4d}+\frac{220}{16d^2}\right].
\]

## 2. A signed Simons test

Use \({\cal P}\) as in S98zh §2, summed over ambient matrix entries. In this notation
\[
 \mathcal P(K)\le a^2\left\{
 B E[2m|K|^2-\operatorname{tr}K^3+w^2\operatorname{tr}K/d]
  +2E\operatorname{tr}(m I-K)^2 K^2 - B |J|^2\right\}.                \tag{zi.3}
\]
In fact the intrinsic equation for R is
\[
 {\mathscr D}R=(1-q)R-a^2 B[(A/a)^2-q\Pi/(d a^2)] .
\]
Pair with K and integrate. The negative-part projection gives
\(-\langle\nabla K,\nabla R\rangle\ge|\nabla K|^2\): this is the firm nonexpansiveness of the Euclidean projection of \(-R\) onto the positive semidefinite cone, applied along parallel frames. Thus the estimate works across multiple eigenvalues, by Lipschitz approximation. The additional derivative cost for ambient K is exactly \(2\operatorname{tr} A^2K^2\), giving (zi.3).

For \(p_0=\mathcal P(K)/(a^2 S)\), Cauchy for the positive form on the scalar \(\operatorname{tr}K\) gives
\[
 \frac{E W_0\operatorname{tr}K}{S}\le
 \frac{S E\operatorname{tr}K+\sqrt{l S n\mathcal P(K)}+
             2\sqrt{101 v}S}{S}
 \le34+1.85\sqrt{p_0}.
\]
Indeed \(\mathcal Q(F,g)=E(W_0-S)g=\mathcal P(F,g)-2EFg\), \(\mathcal P(F)=lS\), and \(\mathcal P(\operatorname{tr}K)\le n\mathcal P(K)\). Hence (zi.2)–(zi.3) yield
\[
 p_0\le 1.03[2+11.18a^2+(34+1.85\sqrt{p_0})/d]+
 2(1+13.72a^2)<6.19+.055\sqrt{p_0}
\]
and thus \(p_0<6.5\). As \(\mathcal P(K)\ge2E|K-pJ|^2\), we get
\(E|K-J|^2\le a^2 S(\sqrt{6.5/2}+a\sqrt{v S})^2<4a^2 S\).

Now \(\operatorname{tr} J^3\le E\operatorname{tr} K^3\) by convexity. For the quartic in (zi.3), use
\[
 (m-t)^2t^2\le (1-t)_+^2 t^2+
             [2(m-1)_++(m-1)^2]t^2\quad(0\le t\le m).
\]
The scalar function \(g(t)=(1-t)_+^2t^2\) has \(g''\le2\) on the nonnegative axis. By spectral overlap and cancellation of linear terms,
\(E\operatorname{tr}g(K)\le\operatorname{tr}g(J)+E|K-J|^2\).
Since \(t_i\le |J|\le\sqrt S<1\), we have
\[
 \mathcal P(K)\le a^2\sum_i[B(1-t_i)+2(1-t_i)^2]t_i^2+98a^4 S.       \tag{zi.4}
\]
Here \(98>1.03[8+11.18+(34+1.85\sqrt{6.5})/.9702]+2(4+13.72)\).

## 3. The normal modes have small fourth moments

We need to distinguish a constant ambient tensor from its moving tangential projection, without assuming pointwise small principal curvatures. Put
\[
 Y=\nu^\top J\nu,\quad Z=J:A^2,\quad H_J=|J\nu|^2,\quad
 M_0=\frac{\sqrt{EY^2}}{a^2\sqrt S},\quad
 M_q=\frac{\sqrt{E qY^2}}{a^2\sqrt S},\quad
 c_0=\frac{EY}{a^2\sqrt S}.
\]
The normal equation gives \({\mathscr D} Y=2(Z-qY)\) and
\(|\nabla Y|^2\le4YZ\) since J is positive semidefinite. Pair the equation with \(Y^{2j-1}\) to get
\(E|\nabla Y^j|^2\le[4j^2/(4j-1)] E qY^{2j}\), \(j=1,2\).
As \(Y\le\sqrt S\), this yields
\[
 \mathcal P(Y)\le a^4 S(M_0^2+M_q^2/3),\qquad
 \mathcal P(Y^2)\le a^4 S^2(M_0^2+9M_q^2/7).
\]
By Cauchy on \(\mathcal P(1,Y^2)\), \(\mathcal P(1)=l a^4 S\),
\[
 M_q^2-M_0^2\le\sqrt{l S}\sqrt{M_0^2+9M_q^2/7},
 \qquad M_q\le M_0+2.17 .
\]
Using \(\widetilde A=aI+e,\ E|e|^2\le a^2S\), one has
\[
 E qY=E Z\le a^2(\operatorname{tr}J+2S+S\sqrt S)
       \le 12.25a^2\sqrt S .
\]
Consequently Cauchy on \(\mathcal P(1,Y)\) gives
\[
 (1-.02977)c_0\le 12.25+.0414\sqrt{M_0^2+M_q^2/3}.
\]
If \(M_0\ge30\), the last two estimates give \(c_0/M_0<.472\) and \(\mathcal P(Y)<1.384 EY^2\), whereas
\[
 \mathcal P(Y)\ge2 E(Y-p EY)^2\ge
 2 EY^2\left(1-c_0^2/M_0^2-2a^2\sqrt{v S}\,c_0/M_0\right)>1.49 EY^2.
\]
We have proved \(E Y^2\le900a^4 S\).

## 4. Removing the angular frame

Let \(C_0=C/a\) with C as in S98zh. In the J eigenbasis,
\[
 (C_0)_{ii}=1-t_i+(E P_0)_{ii}
                  +E[(m-1)\Pi_{ii}]\ge1-t_i-1.69a^2 ,
\]
since \((\sqrt{v S}+S)/(da^2)<1.69\). Write \(T=E x\nu^\top=a C_0+(b-a)N\). By Cauchy and \(E xx^\top\preceq(1+2.1a^2)I\),
\[
 E H_J=\sum t_i^2 N_{ii}\ge
 \frac{a^2}{1+2.1a^2}\sum t_i^2(C_0)_{ii}^2
 \ge a^2\sum t_i^2(1-t_i)^2-5.5 a^4 S .
\]
The two orthogonal pieces \(K-p\Pi J\Pi\) and \(p(J-\Pi J\Pi)\) in \(K-pJ\) give the lower bound
\[
 \begin{aligned}
 \mathcal P(K)&\ge2E|K-pJ|^2
 \ge I_*-2a^4 EF^2 |J|^2+2 E p^2(2H_J-Y^2)\\
 &\ge I_* +4a^2\sum t_i^2(1-t_i)^2-2070a^4 S .
 \end{aligned}
\]
Indeed \(p^2\ge1-2a^2 f\), \(H_J\le\sqrt S Y\), so the cost \(8a^2 E f H_J\) is at most \(8\cdot30\sqrt{v S}\,a^4 S\), and \(2 E Y^2\le1800 a^4 S\). This is where the fourth moment was needed.

Subtract from (zi.4). We get (zi.1) with 2168 instead of 2400, but without the positive part. For \(t_i>1/4\), the orthogonality \(K P_0=0\) and (zi.1)'s already proved variance bound give
\[
 t_i(E P_0)_{ii}
 =E[(J-K)P_0]_{ii}
 \le\sqrt{4\cdot101}\,a^2 S,
 \qquad (E P_0)_{ii}<50a^2 .
\]
As \(C_0\succeq(B/2-.07a^2)I\) by S98zh, this implies \(1-t_i\ge B/2-52a^2\). The cost of taking the positive part in (zi.1) is at most \(104a^4 S\); on \(t_i\le1/4\) the factor is positive anyway. This proves (zi.1). The stated eigenspace assertions follow from \(1-t_i\ge1-\sqrt{.62}\), (zi.1), and \(B=1+O(a^2)\) by the first paragraph of S98zh §1.
