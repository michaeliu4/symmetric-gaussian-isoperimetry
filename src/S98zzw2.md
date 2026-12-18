# S98zzw2. Uniform shifted inverse price on the five quarter chords

S98zzw (W.1) holds with \(p\) any upper bound \(b\le p\le.246\) on the quarter T133 chords \(.22\le b\le .246\), still \(51\le n\le55\), with the following substitutions:
\[
\begin{array}{c|ccc}
 &H\text{ interval}&H-h\ge& h\le\\\hline
 b\le.23&[.400,.525]&.028&.497\\
 b\le.246&[.400,.525]&.033&.492
\end{array}
\]
All other hypotheses and the definition \(\rho=(1-pH)^{-1}\) are unchanged. In particular \(\operatorname{Sym}(MP^{-1})\succeq gbI\) with \(.48\le g\le .50\) must be justified independently. This is a simultaneous price, not a rank exclusion.

**Proof.** First prove the estimate with \(p=b\). Increasing to an upper bound is harmless at the end by \(\rho T-L\ge0\). The corrected S80 bound now gives \(B\le(2+.246^2(.342))/52<.039\), so \(V<6.79\). Also \(a\le (2/.22+.22(.342))/52<.177\) and \(a^2\ge(1-B)/54>.13^2\). Thus \(X\le .039+.246^2(.342)<.061\), yielding \(m=.48b\) since \(.48(2+.061/(1-.744(.246)))<1\).

For the initial scalar bound on \(f(W)\) in §2 use these rows, with \(b_+\) an upper bound, \(d_0\) the required H gap, and coefficient \(\theta\) in place of .68:
\[
 \begin{array}{c|ccc|cc}
 b_+&d_0&t_0=.525+d_0&\theta&\text{low cap}&\text{high minimum}\\\hline
 .23&.028&.553&.66&.605&.000037\\
 .246&.033&.558&.63&.583&.000019
 \end{array}
\]
On \((H,t_0]\) the low cap exceeds
\(b_+ t_0(t_0-.13)^2/[4d_0(t_0-b_+/2)(1-b_+t_0)(1-.525b_+)]\), using monotonicity in t as before. For \(t\ge t_0\) the high minimum is a strict lower bound on the degree-six Bernstein coefficients on \([t_0,.744]\) of
\[
 \theta(t-b_+/2)(t-.525+d_0)^2(1-b_+ t)(1-.525 b_+)
    -b_+ t(t-.13)^2(t-.525).
\]

The derivative proof is identical with \(r\le b/2\) used instead of \(r\le .1105\) in G. Use \(m=.48b,\ p=b\) and in the final degree-five polynomial of S98zzw set
\[
 t=m+(.744-m)z,\qquad z\in[0,1].
\]
Multiply also by \((1-bH)^2\). The resulting polynomial's tensor Bernstein coefficients at bidegree \((9,5)\) on \([.22,.246]\times[0,1]\) in \(b,z\) have strict lower bounds
\[
 \begin{array}{c|cc}
 a\backslash H&.4&.525\\\hline
 .13&.001264&.001058\\
 .177&.000604&.000185
 \end{array}
\]
by taking the same binomial transform in each variable independently. Concavity before clearing denominators still applies in \(a,\rho\). Thus the derivative order is unchanged. The final payment factors are bounded by \(b_+(6.79)[.023+\theta(2(.525-d_0)-.1056)]\), respectively \(<.952,\ <.963\). This proves the stated extension.
