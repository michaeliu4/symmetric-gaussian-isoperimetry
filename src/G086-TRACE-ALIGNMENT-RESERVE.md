# G086. Trace-alignment reserve from the full normal-stability block

In [T096](T096-STRICT-NORMAL-RESIDUAL-MATRIX-AND-SKEW-IDENTITY.md)'s Gaussian stable stationary setting let \(C=3-Eq\), \(T=E x\nu^\top\succ0\), \(M=E\nu\nu^\top\), \(U=\operatorname{tr}T\). The full block residual inequality there rearranges to
\[
 C I+M\succeq b(I+M)T^{-1}(I+M)+EA^2.
\]
There is no commutation hypothesis: the four inverse terms are exactly \(T^{-1}+T^{-1}M+MT^{-1}+MT^{-1}M\). Taking traces and using \(\operatorname{tr}M=1,\ \operatorname{tr}EA^2=Eq=3-C\) gives
\[
 b\,\operatorname{tr}(T^{-1}(I+M)^2)\le (n+1)C-2.
\]
The Hilbert–Schmidt square identity at the optimal scalar alignment \(\lambda=(n+1)/U\) yields
\[
 b\,\|T^{-1/2}(I+M)-\lambda T^{1/2}\|_F^2
 \le (n+1)C-2-\frac{b(n+1)^2}{U}.
\]
In particular \(C\ge b(n+1)/U+2/(n+1)\). Independently Jensen gives \(EA^2\succeq(T-bM)^2\). In an M-eigenframe, with \(m_i=M_{ii}\) and \(t_i=T_{ii}\), the full inequality implies the exact scalar restriction
\[
 C+m_i\ge \frac{b(1+m_i)^2}{t_i}+(t_i-bm_i)^2
\]
by the matrix inverse Cauchy bound and by dropping off-diagonal variance. These bounds quantify alignment near the pressure cap, not a proof that this reserve is small on all rank-four contacts. The original Gaussian geometric hypotheses remain in force.
