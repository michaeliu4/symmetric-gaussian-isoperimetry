# B171. Drift coordinates and a limitation on lossless skew cutoffs

**Scope.** An analytic observation for the quarter-band T175–176 method. It does not exclude a maximizing contact. It describes the cost arising from the choice of the skew coefficient, not the full derivative polynomial, and does not impose any condition on a Gaussian minimizer.

Fix \(a,b>0\), and use \(x>0\), \(z=v/s\), \(B=ab\), \(h=bx\), \(\delta=s^2+hs-1\), \(J=(s^2-1)(v+B)+B\). The scalar drift of the pair \((s,v)\) is \((-s\delta,-J)\); in \((s,z)\) it is
\[
(\dot s,\dot z)=(-s\delta,\,bs(xz-a)).
\]
Let \(r=(\sqrt{h^2+4}-h)/2\), so \(\delta=(s-r)(s+1/r)\), and let \(\kappa=h/(r+1/r)\in(0,1)\). On each side of \(s=r\), set
\[
\ell(s,x)=\left|\frac{s-r}{s+1/r}\right|^\kappa,\qquad I(s,z,x)=\ell(s,x)(xz-a).
\]
Then \(\partial_s\log\ell=h/\delta\), which proves that \(I\) is constant under the scalar drift when \(x\) is held fixed. Since \(I_z=x\ell>0\), the local first integrals are exactly functions of \(I\) at a fixed \(x\).

The coefficient-derivative part of the T176 skew change is \(\nabla c\cdot W\), where
\[
W=-J\nabla s+s\delta\nabla v
  =bs^2(xz-a)\nabla s+s^2\delta\nabla z.
\]
For any trial \(c=F(x,I)\), the exact separation is
\[
\nabla c\cdot W=\lambda|W|^2+\alpha\,\nabla x\cdot W,\quad
\lambda=\frac{x\ell F_I}{s^2\delta},\quad \alpha=F_x+F_I\,(\partial_x I)_{s,z}.
\]
In particular, when \(\lambda>0\), it costs at most \(\alpha^2|\nabla x|^2/(4\lambda)\) to absorb the angular derivative. This is just completion of squares, without any bound on the second fundamental form. It identifies a genuinely nonnegative normal contribution wherever \(F_I/\delta\) has the right sign; it does not certify the angular term or the other \(c\)-terms of T176.

## A sign obstruction to a fully lossless schedule

At fixed \(x\), require the coefficient-derivative term to be nonnegative for *every independent* choice of \(\nabla s,\nabla z\), away from \(s=r\). This stronger condition than the actual Codazzi test forces the two coefficient vectors \((c_s,c_z)\) and \((bs^2(xz-a),s^2\delta)\) to be parallel with a nonnegative multiplier. Indeed, if independent, one can prescribe the two scalar dot products to have opposite signs; if parallel with a negative multiplier, any nonzero common direction makes the product negative. Thus locally \(c=F(x,I)\) with \(F_I/\delta\ge0\). It follows:

1. For \(s<r\), \(c_z\le0\). A nonnegative coefficient cannot vanish at a low-\(z\) cutoff and be positive at higher \(z\) along the same vertical segment in this sector. The T175a obstruction is in this sector: \(s=.88\), \(b=.245\), \(x<.38412\), so \(s^2+bsx<.858<1\).
2. For \(s>r\) and \(xz\ge a\), \(c_s\ge0\). A nonnegative coefficient cannot be positive at a smaller radius and vanish at a larger one along the same horizontal segment. The T180 obstruction is in this sector: \(s=1.016\), \(b\in[.22052,.22054]\), \(x>.25075\), \(z>.92999\) and \(a/b<.63847\), so both \(\delta>0\) and \(xz>a\).

These are local monotonicity statements on segments where the stronger condition is imposed, not a claim those segments are all realized by any particular spectrum. The hypotheses deliberately ignore constraints on allowable jets and do not test the remaining terms in T176. The conclusion is that a nonnegative cutoff with the familiar low-\(z\) and long-radius anchors cannot get both transitions for free by only following the fixed-angle scalar drift on a domain containing those segments. A viable correction must spend some derivative reserve at one of the transitions, alter a different primitive, or use joint jet information. Exact drift coordinates can still separate a nonnegative square on an overlap where cutoff monotonicity is compatible. The characteristic formula is only asserted on \(s\ne r\); joining across the zero characteristic needs a separate regularity argument.
