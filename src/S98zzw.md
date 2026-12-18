# S98zzw. Transfer an inverse-moment cap against the shifted cubic before taking its trace cost

**Scope.** Use the S98zzv odd gap and S98zzl bounds at a maximizing T133 contact with spare-line stability, \(.22\le b\le p=.221,\ 51\le n\le55\). Write the notation of S98zzd:
\[
 S=E\nu\nu^\top,\quad P=I-S,\quad M=EA,\quad F=M+bS,\quad Z=EA^2,\quad
 a=(Eu)^{-1},\quad y=a/b,\quad B=ab,\quad Q=Eq,\quad X=1-Q=B+b^2L,
\quad D_*=(n-1)a^2-1+B,\quad bT=E\operatorname{tr}A(A-a\Pi)^2 .
\]
Fix \(r=gb,\ .48\le g\le.50\) such that \(\operatorname{Sym}(MP^{-1})\succeq rI\) as in S98zzd, and a shift \(h=c a\) with \(r/2\le h\le .497\). Choose
\[
 H\in[.4,.525],\qquad H\ge h+.028,\qquad \rho=(1-p H)^{-1},\qquad
 V=\frac{1+1/.18}{(1-B)^2(1+.471(.22)^2)^2}.
\]
Then the shifted cubic inequality improves to
\[
 c^2gD_*\le(c-1)^2(1-B)(y-g)+T+[(2c-2)y+g]b^2L+
                (2cy-g)b^2\frac{V(\rho T-L)}{1-.023pV}.                     \tag{W.1}
\]
An increased V or H within their respective ranges \(V\le6.79,\ H\le.525\) is harmless here since \(L\le .948T\) by R247. The gain is over using \(1/(1-.744p)\) for \(\rho\) with no denominator. This is a coupled bound; the final fraction need not bound the tangent regression cost in isolation. No rank or contact exclusion is asserted here.

## 1. Preserve two nonnegative errors of the cubic

S98zzl gives \(Z\preceq.744 M,\ S\preceq .744F,\ L<.342\); the corrected S80 trace gives \(a\le(2/.22+.22(.342))/52<.177\). Of course \(a\ge.11\). Also \(X<.056\), and the S80 bound \(M\succeq b(I-XS)/(2+X)\) yields \(M\succeq bI/(2+X/(1-.744p))\succeq m I,\ m=.106\).

Put
\[
 C=M^{-1/2}ZM^{-1/2},\qquad W=M^{1/2}P^{-1}M^{1/2},\qquad
 U=\operatorname{tr}M(C-W).
\]
Then \(M\preceq W\preceq C\preceq.744 I\), by the tangent regression \(Z\succeq MP^{-1}M\). Moreover \(W\succeq rI\) since W is similar to \(MP^{-1}\). The inverse-pressure identity of S98zzd §2 (with R245 and S98zzv (V.2)) gives
\[
 U/b^2\le V(\Phi-L),\qquad
 b\Phi=\operatorname{tr}M(C-aI)^2(I-bC)^{-1}.
\]
Indeed \((1-B)^2\operatorname{tr}(\mathcal K(Z)-S)=b^2(\Phi-L)\), whereas the inverse tangent, R245 and (V.2) give
\(\operatorname{tr}(\mathcal K(Z)-S)\ge(1+.471b^2)^2 U/(1+1/.18)\).
Throughout \(V<6.79\).

By the Schur complement of the first three moments of A,
\(bT\ge\operatorname{tr}M(C-aI)^2\). Preserve the terms
\[
 A_*=\operatorname{tr}M(W-rI)(W-hI)^2W^{-1},\qquad
 E_*=\operatorname{tr}M[(C-rI)^2-(W-rI)^2].
\]
The first is nonnegative by spectrum. Expanding the second as the square of \(C-W\) and the cross term, the latter is nonnegative since
\(\operatorname{Sym}(MW)-rM=M^{1/2}[\operatorname{Sym}(MP^{-1})-rI]M^{1/2}\succeq0\).
Using \(\operatorname{tr}M=(1-B)/a,\ \operatorname{tr}M W=Q-U,\ \operatorname{tr}M W^{-1}=n-1\) gives the cubic of S98zzd §4 with its retained remainders:
\[
 c^2gD_*\le(c-1)^2(1-B)(y-g)+T+[(2c-2)y+g]b^2L+
              (2cy-g)U-(A_*+E_*)/b .                                   \tag{W.2}
\]

## 2. Noncommuting transfer

Let \(f(t)=(t-a)^2[(1-pt)^{-1}-\rho]\). On \(r\le t\le.744\),
\[
 f(t)\le .68 (t-r)(t-h)^2/t .
\]
This is clear through H. For \(H<t\le.553\), use \((t-H)/(t-h)^2\le1/.112\). The resulting ratio is at most
\[
 \frac{p\,t(t-.11)^2}{.112(t-.1105)(1-p t)(1-.525p)}<.624
\]
by monotonicity. Above .553 the ratio \((t-H)/(t-h)^2\) is bounded by \((t-.525)/(t-.497)^2\) since \(x/(x+.028)^2\) decreases for \(x\ge.028\). The quartic
\[
 .68(t-.1105)(t-.497)^2(1-pt)(1-.525p)-pt(t-.11)^2(t-.525)
\]
has degree-four Bernstein coefficients \(>.000031\) on \([.553,.744]\).

Now integrate along the line \(J=W+\tau(C-W)\). The derivative of \(\operatorname{tr}M f(J)\), paired with \(C-W\), has representing matrix
\[
 p K M K+\{K-\rho(J-aI),M\},\qquad K=(J-aI)(I-pJ)^{-1},\quad\{R,M\}=RM+MR ,
\]
by differentiating the resolvent. It is bounded in operator order by
\(.023M+.48\{J-rI,M\}\). To prove this it suffices to bound
\(\{G,M\}-p K M K\succeq0\), where
\[
 G=.0115 I+.48(J-.1105I)-K+\rho(J-aI)
\]
since \(r\le.1105\). Write \(M=mI+D,\ 0\preceq D\preceq J-mI\). With \(k=.27,\ \gamma=.205,\ G_0=G-pkK+pk^2I/2\), we have
\[
 \{G,D\}-pKDK=\{G_0,D\}-p(K-kI)D(K-kI)
 \succeq -(J-mI)[(G_0-\gamma I)^2/(2\gamma)+p(K-kI)^2].
\]
Indeed add the square \((G_0+\gamma I)D(G_0+\gamma I)/(2\gamma)\) to the right expression for the anticommutator before bounding D in the two negative terms. The test reduces to a single commuting polynomial. At \(t\in[m,.744]\), substituting t for J and multiplying by \((1-pt)^2\), check
\[
 (1-pt)^2\left\{m(2G-pK^2)-(t-m)
       \left[(G_0-\gamma)^2/(2\gamma)+p(K-k)^2\right]\right\}\ge0 .
\]
This is concave separately in a and \(\rho\), so the endpoints suffice. Degrees and minima below use the ordinary degree-five Bernstein coefficients on this interval; the columns are \(H=.4,.525\).
\[
 \begin{array}{c|cc}
 a&.4&.525\\\hline
 .11&.001828&.001801\\
 .177&.000722&.000230
 \end{array}
\]
All entries are strict lower bounds. For a direct rational check of these or the quartic, if the polynomial is \(p(z)=\sum_i p_i z^i\) after affine substitution to \([0,1]\), its coefficient at j is \(\sum_{i\le j}p_i\binom ji/\binom di\), where d is the stated degree.

Integration now gives
\[
 b\Phi\le\rho bT+\operatorname{tr}M f(C)
       \le\rho bT+.68A_*+.023U+.48E_* .
\]
Rearranging the inverse-pressure upper bound for U,
\[
 (1-.023b V)U\le b^2 V(\rho T-L)+ b V(.68A_*+.48E_*) .
\]
Finally \(bV[.023+.68(2h-r)]\le .221(6.79)[.023+.68(.994-.1056)]<.942\); thus both residuals are paid by the last term of (W.2), proving (W.1).
