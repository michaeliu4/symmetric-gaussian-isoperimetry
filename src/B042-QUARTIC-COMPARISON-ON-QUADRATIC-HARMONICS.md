# B042. Exact quartic comparison on the quadratic angular sector

This is a local algebraic input for the [half-density angular comparison](B039-RADIAL-HALF-DENSITY-AND-STEIN-SIGN-REDUCTIONS.md), not a stability proof for arbitrary deformations. Use normalized integration on \(S^{n-1}\). Let \(Y(\theta)=\theta^\top M\theta\) with real symmetric trace-zero \(M\). Write \(S_2=\operatorname{tr}M^2,\ S_4=\operatorname{tr}M^4,\ D=n(n+2)(n+4)(n+6)\). Then
\[
 E_\sigma Y^4=\frac{12S_2^2+48S_4}{D},
 \qquad
 E_\sigma|\nabla_\sigma Y|^4
   =16\frac{(n^2+6n+12)S_2^2+2n(n+2)S_4}{D}.
\]
Indeed \(|\nabla_\sigma Y|^2=4(\theta^\top M^2\theta-Y^2)\). For a standard Gaussian \(g\), expanding \(\det(I-2tM-2vM^2)^{-1/2}\) gives \(E(g^\top M g)^4=12S_2^2+48S_4\) and \(E[(g^\top M g)^2(g^\top M^2g)]=2S_2^2+8S_4\). The second moment of \(g^\top M^2g\) is \(S_2^2+2S_4\). Divide each by the corresponding even radial moment of \(|g|\) to obtain the two formulas.

In particular
\[
 E_\sigma|\nabla_\sigma Y|^4-\tfrac43 n^2 E_\sigma Y^4
   =\frac{16[6(n+2)S_2^2-2n(n-2)S_4]}{D}.
\]
Trace zero implies every eigenvalue squared is at most \((n-1)S_2/n\), by Cauchy on the other eigenvalues. If \(t\) is the largest squared eigenvalue divided by \(S_2>0\), then \(S_4/S_2^2\le t\) and also \(\le t^2+(1-t)^2\). Splitting at \(t=1/2\) yields \(S_4/S_2^2\le ((n-1)^2+1)/n^2\). The displayed gap is therefore positive in rank seven for every nonzero \(Y\) (use \(37/49<27/35\)); diffuse modes are not required in that rank.

For a sphere of radius \(R\) and pressure \(b\) put \(s=bR,\ R^2=n-1+s\). In B039's \(X\) coordinate, direct differentiation gives the exact quartic radial coefficient
\[
 -\rho_n(R)A_{XXX}(X(R))
 = (n-1+s)\bigl(4n-12+3s/2+s^2/4\bigr)+(n+1)(s/2+s^2/4).
\]
One way to check the formula is to differentiate \(A_X=2n-(n+1-r^2)(n+1-r^2+br)/2\) in r, obtaining \(F=2r(n+1-r^2)+b(3r^2-n-1)/2\); then \(\rho_n A_{XXX}=rF+r^2F'-r^2(\sqrt{\rho_n})'F/\sqrt{\rho_n}\). At \(r=R\), the last logarithmic derivative is \(-b/2\). For \(n\ge3\) the displayed negative coefficient is increasing in \(0\le s\le2\), and is at most \((n+1)(4n-6)\). Thus if \(C=-\rho_n(R)A_{XXX}(X(R))/3\),
\[
 D\,\big[E_\sigma|\nabla_\sigma Y|^4-C E_\sigma Y^4\big]
 = [16(n^2+6n+12)-12C]S_2^2+[32n(n+2)-48C]S_4.
\]
Using the bound on \(S_4/S_2^2\), the difference is positive for every nonzero quadratic harmonic in ranks \(3\le n\le8\) throughout this pressure cap. Under the narrower \(\chi_6\) pressure cap \(b<.44930\) it is also positive for ranks nine and ten: the same-pressure \(s\) is less than \(1.46\) for both, and substituting \(s=1.46\) in the explicit upper bound for \(C\) gives a strictly positive difference even at the trace-free bound on \(S_4/S_2^2\).

This matches the comparison between the angular fourth-order gradient term and the radial fourth-order remainder found by combining the local second variation with six times the B039 intercept. It only addresses a pure degree-two leading mode with the reference-sphere coefficient. Higher angular modes, the volume-centering offset, nonuniform remainder estimates, and a global mechanism forcing any unresolved contender into the regime are not supplied here. No rank contact is excluded by this packet alone.
