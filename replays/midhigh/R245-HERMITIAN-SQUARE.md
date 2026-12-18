# R245. A noncommuting regression sandwich by square completion

This is a matrix lemma for the T133 setting, not a pressure exclusion. Use \(M=EA,\ S=E\nu\nu^\top,\ F=M+bS=Ex\nu^\top,\ C=SF^{-1}\), with \(M,S\succ0\), \(E xx^\top=I-S+bF\). The following conclusions concern the ordinary symmetric parts in the ambient Euclidean metric; **no commutation** of M and S is assumed.

On the first and second rows the inputs are respectively S98zzf §1 and R166, with the usual transfer \(Z\preceq cM\Rightarrow S\preceq cF\). The third is an optional strengthening of the second given the indicated better c.
\[
\begin{array}{c|rr|rrr}
 b&m/b&c&\operatorname{Sym}(SM^{-1})\text{ floor}
 &\operatorname{Sym}C\text{ floor}&\operatorname{Sym}C\text{ cap}\\\hline
 [.20,.22]&.480&.70&m&m&.742\\
 [.22,.25]&.471&1.10&m&m&1.183\\
 [.22,.25]&.471&1&m&m&1.067
\end{array}                                                        \tag{245.1}
\]
Here \(M\succeq mI,\ S\preceq cF\) are inputs. In particular the factor in S98zzf §4 is \((1+bm)^2\) in place of \((1+.075b)^2\) in its inverse comparison.

## 1. An operator interval coming from the same covariance

Taking the Schur complement in the position-normal Gram gives
\[
 0\preceq I-S+bF-FS^{-1}F
 =I-(2+b)M-(S-M)S^{-1}(S-M).
\]
Thus \(M\preceq (2+b)^{-1}I\) (see also R170/R177). Instead of taking this last upper bound, retain the square. In the coordinates
\(J=M^{-1},\ D=M^{-1/2}SM^{-1/2}\), it says
\[
 L=D+D^{-1}+bI\preceq J\preceq I/m=U,\qquad D\preceq cI/(1-bc).
\]
Alternatively, in the coordinates \(J=F^{-1},\ D=F^{-1/2}SF^{-1/2}\), it says
\[
 L=D+D^{-1}-bI\preceq J\preceq(I-bD)/m=U,\qquad D\preceq cI.
\]

For either coordinate set, let \(W\) be a real function of D, and \(r>0\). As \(0\preceq K=J-L\preceq U-L\), we have
\[
 \operatorname{Sym}(WJ)\succeq WL-\frac{(W-rI)(U-L)(W-rI)}{4r}
   =\frac{L(W+rI)^2-U(W-rI)^2}{4r}.
\]
Indeed add the nonnegative square \((W+rI)K(W+rI)/(4r)\) before replacing K by its upper bound in the negative term. Congruence by the inverse square root of M or F shows that the desired lower bounds correspond exactly to \(\operatorname{Sym}(WJ)\succeq0\) with \(W=D-mI\); the upper bound uses \(W=A I-D\) where A is the proposed cap.

## 2. The lower bounds

Let z denote an eigenvalue of \(D/m\), \(u=mz\). At \(r=4m\) it suffices in the two coordinate systems respectively to check
\[
 (z-1)^2(9-z)+(z+3)^2 Q\ge0,\qquad
 Q=u^2+bu\quad\text{or}\quad Q=\frac{u^2}{1-bu}.
\]
This follows by direct expansion; in particular **the first row follows simply from \(z\le9\)**. For the second system throughout the higher band, \(z\le1.10/.10362<11\). If \(z\ge9\), then \(Q\ge(9\cdot.10362)^2/(1-.22(9\cdot.10362))>2(10/14)^2\), as required.

For the first system in the higher band \(z\le1.10/(.725\cdot.10362)<14.65\). Use \(r=4.70m\). It suffices to check
\[
 [1+.10362^2z^2+.22(.10362)z](z+3.70)^2-z(z-5.70)^2\ge0 .
\]
For a short check, substitute \(z=(a+d v)/(1+v)\) on the two consecutive intervals with endpoints \(0,1.10,14.65\). After multiplying by \((1+v)^4\), all coefficients are \(>.641\) on each.

## 3. The upper bounds

For \(W=A I-D\) in the second coordinate system the polynomial sign is
\[
 m(1+u^2-bu)(A-u+r)^2-u(1-bu)(A-u-r)^2\ge0,\qquad 0\le u\le c.
\]
Use the smallest b in each row because the ratio \(L/U=m[1+u^2/(1-bu)]/u\) increases with b. The same substitutions as above using two intervals \(0,t,c\) give these strict coefficient lower bounds:
\[
\begin{array}{c|rr|rr}
 A&r&t&[0,t]&[t,c]\\\hline
 .742 &.114&.310&.000190&.000033\\
 1.183&.228&.410&.001119&.001119\\
 1.067&.193&.388&.000105&.000085
\end{array}
\]
All checks here are on quartics, and the matrix interval, not a numerical sampling of eigenframes, is what eliminates the skew part.
