# B046. A common finite witness for all prescribed-dimensional high-ambient defects

**Theorem (non-effective).** Use the checked [B045 eventual convexity](B045-UNIFORM-EVENTUAL-CONVEXITY-ALL-MASSES.md), [G029/R27 ordinary rank cap](G029-OFF-HALF-FINITE-ATTAINMENT.md), and the strictly coercive [Rank R125 pressure comparison](RANK-R125-COERCIVE-SMALL-PRESSURE-COMPARISON.md). There is a universal finite \(M\) such that, simultaneously for all \(N\ge M\) and all nondegenerate \(m\) (larger-side mass, including one half),
\[
          I_N(m)=\min\{I_M(m),\ J_N(m)\},
          \qquad J_N(m)=\min_{1\le k\le N} j_k(m).                 \tag{46.1}
\]
Moreover every nonround minimizer in those \(N\) is, after the larger-chamber choice (one side at half), a convex cylinder with smooth compact essential factor of dimension at most \(M\), and is also minimizing after being realized in \(\mathbb R^M\). Thus nonround equality cases, not only strict value defects, have a universal effective-rank ceiling. The threshold is not known quantitatively. This is a structural result rather than an exact value in a new explicit dimension.

**Proof.** Take \(N\) large enough for B045 at all masses. Use Gaussian BV existence in that dimension and the B045 convex orientation. At \(m>1/2\) its multiplier in that orientation is \(-b<0\) by the concave variational upper support. At \(m=1/2\) one may also choose a convex chamber with strictly negative multiplier when \(N\) is sufficiently large: if \(b=0\) at unboundedly many dimensions, orient to \(Eu\ge0\) and use the exact-half \(b=\delta=0\) signed case of T115 with the prescribed sphere competitor. If \(b>0\), the B045 proof produces the convex orientation with \(H-u=-b\); its contradiction argument extends verbatim to this more precise conclusion. No extra free-line test is used before passing to bona fide dimension-free minimizers in the nonvanishing-pressure case of that proof.

Let \(r\) be the effective dimension of the compact convex core; a slab has \(r=1\). Its perimeter and mass agree with those of the original minimizing chamber. It is itself even volume-stable in \(\mathbb R^r\), since any better competitor there could be padded into \(\mathbb R^N\). If \(r\ge2\), the exact R27 argument recalled in G029 applies to this *ordinary* stable core and gives \(b\le2/\sqrt{r+1}\); the later convexification step of G029, which requires a free line, is **not** used here.

Choose \(M\) at least the dimensions required by these shape/sign statements and so large that \(r>M\) implies the large boundary dimension and small positive pressure conditions of R125. For a winner with \(r>M\), R125 gives
\[
 P+b(m-1/2)\ge C+\eta P\,\mathcal B,\qquad
 C=\min_{2\le k\le r}\sup_{0<s<1}\{j_k(s)+b(s-1/2)\}.
\]
At the arbitrary actual mass \(m\), take \(s=m\) in every supremum. Thus \(C\ge J_N(m)+b(m-1/2)\) because \(r\le N\). Admissible centered cylinders give \(P=I_N(m)\le J_N(m)\). Both inequalities must be equalities and \(\mathcal B=0\), so R125's equality statement yields a round factor (and winning rank in \(J_N\)). This argument never exchanges a minimum with a supremum.

If \(r\le M\), realize the very same factor padded in \(\mathbb R^M\). It gives \(I_M(m)\le P=I_N(m)\), while the reverse inequality is monotone padding. Every minimizer therefore realizes one of the values in (46.1), and both values are upper bounds, proving the formula and the nonround assertion. For masses below one half reflect by complement. In dimensions below \(M\), the effective rank (when a convex factor exists) is of course at most \(M\).

Sending \(N\to\infty\) in (46.1) recovers [B037's](B037-FINITE-DIMENSION-DETERMINATION.md) dimension-free value identity. The new ingredient here is that the representation holds already at every sufficiently large *prescribed* ambient dimension; nonround prescribed-dimensional equality cases are also reduced. Neither a numerical bound on \(M\), nor correctness in a dimension known to exceed \(M\), follows from the compactness comparisons. Ordinary fixed-ambient convexification at smaller explicit dimensions is separate.

**Internal review.** Rank checked the ordinary R27 trace cap on the realized compact factor, the pressure-sign refinement at half, and the equality passage through R125. No upper bound on the threshold is asserted.
