# R260-full-gradient. A polar width paid by one translated cubic

**Scope.** Use the S-OPTION-18, 19, 20 core, G302/304 notation and \(0<b\le b_*=.18\). No cutoff of the predictor and no weak/strong shear split are needed here:
\[
 G=NF^{-1}-aI,\quad f=\nu^\top G\nu,\qquad
 \boxed{\quad W_G:=\|\nabla f\|_2/\sqrt D<.051+.52r+.20D .\quad}        \tag{260.1}
\]
This is a conditional estimate, not an exclusion. Write \(S=\Sigma^{1/2}, U=S^{-1}FS^{-1}, I(\psi)=\mathrm{tr}\,\Sigma\psi(U), C_0=N-F\Sigma^{-1}F,\ c=\mathrm{tr}\,C_0=\kappa b^2D,\ J_0=S^{-1}C_0S^{-1}\). Operator norm is \(\|\cdot\|\), Hilbert–Schmidt norm \(|\cdot|\). Recall
\[
 \begin{gathered}
 g=.495,\quad U\succeq gbI,\quad r=I[(u-gb)(u-a)^2]/(bD),\quad h=(\|U\|-a)_+\le .119,\\
 D\le.20,\quad .80\le y=a/b\le1-.575\gamma D,\quad \kappa\le.986,\quad
 .446+r<g-(2-g)(.0324)(.986)+r\le\gamma\le .575,\\
 \|\Sigma\|<1.009,\quad \|\Sigma^{-1}\|\le K=1.098,\quad
 \|N\|<.097,\quad b\|F^{-1}\|\le2.04,\quad c/D\le .032.
 \end{gathered}
\]
The floor on \(\gamma\) uses (302.1).

## 1. The skew is perpendicular, not a linear error

Set \(V=\operatorname{Sym}G,\ B_m=S(U-a)S^{-1},\ L_0=M(I-N)^{-1}=B_m+aI-bC_0(I-N)^{-1}\). The S-OPTION-19/R254 estimates give
\[
 \|L_0\|\le .183+h,\quad \|B_m-(U-aI)\|\le .083 c,\qquad
 |B_m-B_m^\top|\le .37c .
\]
Indeed use \(1.009K(.299)/4\) for the Sylvester cost; for the skew use
\(B_m-B_m^\top=S^{-1}[\Sigma,U]S^{-1}\) with
\([\,\Sigma^{-1},U\,]=[J_0,U]\), giving \(K^2(1.009)^2(.299)c\).
Since \(G=B_m+C_0F^{-1}\), we have
\[
 \operatorname{osc}V\le .091+h+.37D,\qquad
 \|G\|\le\max\{.505 b,h\}+.366D,\qquad
 |G-G^\top|\le(.37+2.04/b)c.
\]
Here each rank-one summand \(v w^\top\) in \(C_0F^{-1}\), taken in a spectral decomposition of \(C_0\), costs at most \(|v||w|\) in symmetrized width. For the skew of this product center \(F^{-1}\) at \(\|F^{-1}\|/2\).

The matrix \(GN\) is symmetric, so
\[
 E|V\nu|^2=E|G\nu|^2+\tfrac14 E|(G-G^\top)\nu|^2,\qquad
 E f=bD\gamma
\]
by \(\mathrm{tr}\,GF=0\) and \(\Gamma=G:(N-aF)\). The last term of the first equality is at most
\(.097(.37b_*+2.04)^2 b^2D^2/4<(.446bD)^2\), already paid by \((Ef)^2\). In particular
\(E|\Pi V\nu|^2\le E|G\nu|^2\), \(\Pi=I-\nu\nu^\top\).

To bound the latter use the G297/R251 expansion
\[
 E|G\nu|^2=I[u^2(u-a)^2]+2\mathrm{tr}\,B_m(B_m+aI)C_0
 +\mathrm{tr}\, C_0\Sigma^{-1}C_0+\mathrm{tr}\,GC_0 G^\top.
\]
The signs in the mixed term use the nonnegative diagonal of \(\Sigma J_0\) in the U basis; hence it costs at most \(2h(.18+h)c\). The first term is bounded by
\((gb)^2(D-c)+.18(.2691+h)rD\) by the quadratic chord. We obtain
\[
 E|G\nu|^2/D\le V_0:=.00797+.01152h+.096h^2+.18(.2691+h)r+.005D.
\]
Indeed combine the last summand with the retained \(-(gb)^2c\), using
\(\max(.505b,h)^2-(gb)^2\le .010 b^2+h^2\) and
\(.032(.366)(.238+.366(.20))+K(.032)^2<.005\).

## 2. Center only on the residual

From \(\nabla f=2AV\nu\), \(A=d\nu\), and
\(E|A-L_0\Pi|^2/(b^2D)\le\kappa+\gamma-\lambda\) (R246), center V at its spectral midpoint on \(A-L_0\Pi\) alone:
\[
 W_G\le 2(.183+h)\sqrt{V_0}
 +.18(.091+h+.37D)\sqrt{.875+.275r+.321D+.76\sqrt D}.
\]
Here S-OPTION-20 pays the actual variance together with \(-\lambda\), since the coefficient of \(-(.29-\lambda)\) there exceeds one. Bound the first term by \(2.1V_0+(.183+h)^2/2.1\). The last radical is at most
\(.9375+.1375r+.1605D+.38\sqrt D<1.16\) by the tangent at 1. Use 1.16 on the .37D term and pay
\(.0684(.091+h)\sqrt D\) by \(.016D+.0684^2(.091+h)^2/.064\).
Thus the target minus \(W_G\) is at least \(C+A_1r+B_1D\), with
\[
\begin{split}
 A_1&=.52-2.1(.18)(.2691+h)-.02475(.091+h),\\
 B_1&=.20-2.1(.005)-.18(.37)(1.16)-.02889(.091+h)-.016,\\
 C&=.051-2.1(.00797+.01152h+.096h^2)-(.183+h)^2/2.1\\
 &\hspace{12mm}-.18(.9375)(.091+h)-.0684^2(.091+h)^2/.064 .
\end{split}
\]

## 3. Use the top atom and translate by its excess

Take \(w=.54,\ \omega=wh\). The translated cubic of S-OPTION-18 gives, if \(h>0\),
\[
 \frac{(h+.305b)(h-b\omega)^2}K
 \le I[(u-gb)(u-a-\omega a)^2]
 \le b\{.505\omega^2+D(r-.926\omega-.75\omega^2)\}.
\]
Indeed the first inequality keeps just the top atom, since \(h>b\omega\). The second uses \(I[(u-gb)(u-a)]=(g/y)D-c\), \(a^2I(u-gb)=b[y-g(1+D)]\) and \(g+.575\gamma>.75\).
Divide by b and evaluate the left at \(b_*\) to see
\[
 r\ge .926wh+.75w^2h^2+\frac{h^2}{D}P,\qquad
 P=\frac{(h+.0549)(1-.18w)^2}{.18K}-.505w^2.
\]
This also holds for \(h=0\). All of \(A_1,B_1,P\) are positive on \([0,.12]\). Hence
\[
 C+A_1r+B_1D\ge C+A_1(.926wh+.75w^2h^2)+2h\sqrt{A_1 B_1P}.
\]
The factor \(2\sqrt{A_1 B_1P}\) is concave: with \(a_1=-A_1'/A_1,\ b_1=-B_1'/B_1,\ p=P'/P\) positive, four times the second derivative divided by the function equals
\(-(a_1-b_1)^2-2p(a_1+b_1)-p^2\).
At the endpoints it exceeds \(.111+1.373h\) (values above .111038 and .275876, respectively). Substitution gives the lower bound
\[
 .002354-.061502h+.51170h^2-.08809h^3>0
\]
by \(h\le.12\) and negative discriminant. This proves (260.1).