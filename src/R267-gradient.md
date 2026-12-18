# R267. Charge the fitted normal gradient to the fourth spectral moment

Assume R266-window, including the two exterior estimates. Put \(B=.22,\ g=.492,\ e=.0223,\ k=\kappa\) and use the notation of R260-full-gradient, in particular \(G=NF^{-1}-aI,\ V=\operatorname{Sym}G,\ f=\nu^\top V\nu\),
\(S=\Sigma^{1/2}, U=S^{-1}FS^{-1}, I(\psi)=\operatorname{tr}\Sigma\psi(U)\), and \(r=I[(u-gb)(u-a)^2]/(bD)\) with spectral dummy u. Then
\[
 W=\|\nabla f\|_2/\sqrt D< W_*:=.063+.82r+.40D.                       \tag{267.1}
\]
The gain is to project the gradient tangentially **before** inserting the affine regression. This changes the leading price at the weak end from \(2g b^2\) to \(2g^2 b^2\). The term lost in tangential projection is then bounded by the unknown W itself with a small factor.

## 1. Common prices

The needed data are
\[
 .20\le b\le .22,\quad D\le.216,\quad .78\le y\le1-.579\gamma D,
 \quad k\le.46,\quad\gamma\le.604,\quad
 U\succeq gbI,\quad b\|F^{-1}\|\le2.055 .
\]
Here \(c=b^2Dk\le eD,\ C_0=N-F\Sigma^{-1}F,\ J_0=S^{-1}C_0 S^{-1}\), \(h=(\|U\|-a)_+,\ \rho=B+h\), and \(\gamma\ge g-1.508e+r>.458+r\). We have
\[
 h<.14,\quad \|\Sigma^{-1}\|\le K=1.06,\quad\|\Sigma\|\le s_*=1.013,\quad
 \|N\|\le s_*\rho^2+c<.137,\quad
 r\ge .45h+(.10+3.42h)h^2/D .                                  \tag{267.2}
\]
Indeed R265's translated cubic with \(\omega=.142\) works at .14: the translation margin is above .0047, \(1+.36(.14)<K(1-.216e)\) and the top summand comparison clears by .00033 or more at \(y=.78,1\). Translate again with \(\omega=.48h\); the top summand gives as in R260
\[
 r\ge 2(g-e)(.48)h+
 \left[\frac{(h+.06336)(1-.22(.48))^2}{.22 K}-.508(.48)^2\right]\frac{h^2}{D},
\]
which proves (267.2).

Put \(B_0=F\Sigma^{-1}=SUS^{-1}\) and \(L_0=M(I-N)^{-1}\). We have
\[
 \|B_0-U\|\le.10c,\quad
 \|L_0-B_0\|\le bc/.863,\quad
 \|G\|\le \max(.508 b,h)+.211D,\quad
 \operatorname{osc}V\le .112+h+.216D,\quad
 |G-G^\top|\le(.42+2.055/b)c.
\]
As in R260 use \(s_*K\rho/4<.10,\ K^2 s_*^2\rho<.42\) for the Sylvester and skew estimates, and \(G=B_0-aI+C_0F^{-1}\); the symmetrized width of \(C_0F^{-1}\) is at most \(2.055c/b\). The skew uses Hilbert–Schmidt norm.

With \(\Pi=I-\nu\nu^\top\), one has
\[
 E|\Pi V\nu|^2\le E|G\nu|^2,\qquad
 E|G\nu|^2/D\le N_0=(gB)^2+.000019+.00982h+.0669h^2+
                           B(\rho+gB)r+.0022D .
\]
Indeed as in R260, \(GN\) is symmetric, so the extra skew price in \(E|V\nu|^2\) is at most
\(.137(.42B+2.055)^2 k^2b^2D^2/4\), paid by \((Ef)^2=(bD\gamma)^2\). For \(N_0\) use the expansion in R260 §1, with
\[
 2h(B+h)e,\qquad (.016B^2+h^2)e,\qquad
 \{.211e(.28+.211(.216))+Ke^2\}D
\]
for the mixed term, unperturbed norm term after retaining \(-(gb)^2 c/D\), and remaining errors, respectively.

Since \(\nabla f=2AV\nu\), use \(E|A-L_0\Pi|^2\le (k+\gamma-\lambda)b^2D\) as in R246. Center V at its spectral midpoint on the error only; also \(A=\Pi A\). This gives
\[
 W\le 2\|\Pi L_0\Pi V\nu\|_2/\sqrt D+.227(.112+h+.216D),            \tag{267.3}
\]
where \(.22\sqrt{.46+.604}<.227\).

If \(h\ge .05\) the standard estimate already suffices. Bound the first term by \(2.1 N_0+(.222+h)^2/2.1\), using \(\|L_0\|\le .222+h\). Subtract from \(W_*\), including the error. The result is \(C(h)+A(h)r+B_1D\) with \(A(h)>.603,\ B_1>.345\); C is concave with values above \(-.03504,-.08690\) at .05 and .14. By (267.2) the two positive terms sum to at least
\[
 h[.603(.45)+2\sqrt{.603(.345)(.10+3.42(.05))}]>.741h,
\]
enough by endpoints.

## 2. The weak end \(0\le h\le .05\)

Here we keep both projections in (267.3). First estimate \(E|B_0 G\nu|^2/D\). Define
\[
\begin{aligned}
 X_0&=(gB)^4+2\rho^3he+(\rho+.0005)^2e(.112)^2,\\
 Y_0&=B(\rho+gB)(\rho^2+(gB)^2),\\
 Z_0&=K^2s_*\rho^2(1+2(.112)\rho s_*)e^2+
                (\rho+.0005)^2e(.211)(.224+.211(.216)).
\end{aligned}
\]
Then
\[
                    E|B_0G\nu|^2/D\le X_0+Y_0 r+Z_0 D .             \tag{267.4}
\]
Indeed use \(N=F\Sigma^{-1}F+C_0,\ GF=S[U(U-aI)+J_0]S\), so the first part is
\[
 \operatorname{tr}\Sigma U[U(U-aI)+J_0]^2U .
\]
Its pure spectral term is \(I[u^4(u-a)^2]\le D[(gB)^4+Y_0 r]\) by factoring \(u^4-(gb)^4\) and \(I[(u-a)^2]=D-c\). The square on \(J_0\) is at most \(s_*\rho^2 K^2 c^2\). In each mixed term, move the last U around to the left and past \(\Sigma\) to obtain
\(\operatorname{tr}\Sigma U^3(U-aI)J_0\le\rho^3 h c\)
by nonnegativity of the diagonal of \(\Sigma J_0\) in the U basis (G302). The commutator costs at most
\(s_*^2\rho Kc\cdot\rho^2(.112)Kc\)
per term, since \(|[U,\Sigma]|\le s_*^2\rho|J_0|\) and \(\|U-aI\|\le.112\). Finally the term from \(C_0\) is bounded by \((\rho+.0005)^2(.112+.211D)^2c\) since \(.10c<.0005\). These are exactly the charges in (267.4).

For \(V-G\), use the skew estimate and \(\sqrt{\|N\|}\le \rho\sqrt{s_*+.46(.216)}\):
\[
 2\|B_0(V-G)\nu\|_2/\sqrt D \le .23\rho^2\sqrt D
                        \le .05D+.2645\rho^4.
\]
For \(L_0-B_0\) applied to \(\Pi V\nu\) the corresponding cost is at most \(.0024D\) by the bounds above (\(\sqrt{N_0}<.193\)).
For the term \(f\Pi B_0\nu\), subtract the spectral midpoint of U; thus \(2|\Pi B_0\nu|\le.112+h+.20c\le O:=.116+h\).
Ordinary even stability gives \(\|f\|_2^2\le D W^2+(bD\gamma)^2\). If \(W\ge W_*\), this last charge is bounded by
\[
 O\sqrt{W^2+.133^2D}\le O W+.019D
\]
using \(W_*\ge .063+.82(.45)h\).

Thus use \(H=.013+.135h\), (267.3) and twice the square root of (267.4) bounded by \(H+(X_0+Y_0r+Z_0D)/H\). If (267.1) fails,
\[
\begin{split}
 0&\ge C+A r+B_1D,\\
 A&=.82(1-O)-Y_0/H,\quad
 B_1=.40(1-O)-.019-.0024-.05-.227(.216)-Z_0/H,\\
 C&=.063(1-O)-H-X_0/H-.2645\rho^4-.227(.112+h).
\end{split}
\]
But \(A>.320,\ B_1>.195,\ C>.00475-.43h\). To verify, multiply each difference by H: the polynomials are concave by expansion (all coefficients from degree two onward negative), with endpoints respectively above .000145, .000222 and .0000038. Apply (267.2) and the chord
\(2\sqrt{.32(.195)(.10+3.42h)}>.157+2h\), checked at zero and .05. Then the right side exceeds
\(.00475-.129h+2h^2>0\), a contradiction.
