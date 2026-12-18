# G114. Exact midpoint version of the radial transform

This is a speedup only, not a new mathematical input or a new exclusion. The earlier G105 matrix formula for degree \(N=96\) was applied on both halves \([a,c],[c,b]\) of an interval with \(c=(a+b)/2\). Instead let q clear \(a,b,c\), \(m=qc,\ v=q(b-c)\), and \(U=\mathrm{lcm}_{0\le i\le N}\binom Ni\). For a polynomial \(p(x)=\sum p_ix^i\) with integer numerators (keep its common denominator outside) the Horner translation
\[
             \sum_i p_i q^{N-i}(m+s)^i=\sum_j d_j s^j
\]
uses only additions and multiplication by m. Put \(y_j=d_j v^j U/\binom Nj\). The exact right-half Bernstein coefficient at index i, on the common scale \(Uq^N\), is
\[
 \sum_{j\le i}\binom ij y_j.
\]
The left half is the same with signs \((-1)^j\) and reversed order of i. This follows immediately from the Bernstein coefficients of \(z^j\) at degree N. Hence one Taylor translation and separate even/odd binomial transforms give the same integer rows, with the same denominator scale for every polynomial tested. Both implementations agreed identically on exact polynomial checks at symmetric, short, irregular, and large endpoints; the proof is the basis formula, not that check. Spectral and short-interval degree-ten tests can still use the original direct Bernstein transform.

**Internal review.** The coordinator checked the change of basis by Taylor translation and reversal of the left-half parameter. This is a speedup for scalar certificates, not a new classification step.
