# G208a. A matrix and all-orders extension by an osculating optimizer

No additional geometric assumptions are used. This is an identity of quadratic forms. Replace an off-axis scalar \(v_j\) in G208 by a column in \(\mathbb R^l\). Couple any auxiliary variables and any entries of the aggregate columns
\[
             \sum_j r_j^i v_j,\qquad 0\le i\le h,
\]
through an arbitrary quadratic. Take any symmetric matrix diagonal
\[
      D(r)=A+Br-Cr^2\succ0,\qquad C\succeq0
\]
on the whole interval. Matrices need not commute. The G208 comparison remains true for \(h=2\), replacing scalar diagonal costs by \(v_j^{\mathsf T}D(r_j)v_j\). More generally for any \(h\ge1\), a positive rule on that interval matching the counting moments through order \(2h-1\), supported on both endpoints and \(h-1\) interior nodes, simultaneously gives the most adverse diagonal-plus-aggregate test over measures with those moments. The latter formulation only invokes such a rule when available; G208 constructs the needed one directly for \(h=2\).

**Proof.** The squared support integrand is now
\(\psi(r)=q(r)^{\mathsf T}D(r)^{-1}q(r)\), with q any column polynomial of degree at most h. At any interior point \(r_0\) write \(u=r-r_0,\ Y=D^{-1}q=\sum_{i\ge0}Y_i u^i\), and osculate by the polynomial \(V=\sum_{i=0}^{h-1}Y_i u^i\). Completing squares at this polynomial gives
\[
 \psi=2q^{\mathsf T}V-V^{\mathsf T}DV+(Y-V)^{\mathsf T}D(Y-V).
\]
Taking just the coefficient of \(u^{2h}\) now gives the exact nonnegative identity
\[
   \frac{\psi^{(2h)}(r_0)}{(2h)!}
       =Y_{h-1}^{\mathsf T}C Y_{h-1}
             +Y_h^{\mathsf T}D(r_0)Y_h\ \ge0.
\]
The degree-\((2h-1)\) Hermite majorant follows by simple endpoint and double interior contacts. Its remainder sign is that of the product of the two endpoint differences times a square. The ellipsoid containment and aggregate substitution in G208 finish the proof, with one *vector* per atom. The argument is a direct positive-square identity and needs no estimate of rational derivatives or determinant conditioning.

In particular **any affine positive matrix diagonal** works, and so do its positive Schur complements (append zero aggregate coefficients to eliminated entries). For example one can remove arbitrary negative terms of the form \(-E(r)^{\mathsf T}F(r)^{-1}E(r)\) from a diagonal when the enlarged block is affine positive. This qualification concerns dependence on each off-axis coordinate; the coefficients may still depend freely on the fixed moments and external variables.
