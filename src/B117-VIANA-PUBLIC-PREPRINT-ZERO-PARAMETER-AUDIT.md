# B117. Audit of the zero-parameter criticality statement in Viana's public preprint

**Scope.** This note concerns Lemma 4.2 **as written in the publicly accessible arXiv v2** of [Viana, arXiv:1907.09445](https://arxiv.org/pdf/1907.09445). It is not a counterexample to the projective isoperimetric classification or to the Gaussian conjecture. The final [JDG text](https://doi.org/10.4310/jdg/1695236595) has not been inspected here. This matters to the literature-dependent route B059 because [Chen's dimension-free preprint](https://hexagonmath.org/2611.00518v1) invokes the projective classification, not just a special minimal-surface case.

Take the antipodally invariant Clifford torus
\[
 \Sigma=S^1(r)\times S^1(s)\subset S^3,\qquad r^2=1/3,\quad s^2=2/3 .
\]
Write \(x=(ru,sv)\) and \(N=\pm(su,-rv)\) with \(u,v\in S^1\), choosing the sign giving the paper's \(H>0\). Its two principal curvatures have unequal absolute values \(s/r,r/s\); thus \(H\ne0\) and \(|A|^2\) is constant. It is two-sided and volume-preserving stable in \(\mathbb{RP}^3\): antipodal descent imposes \(k+\ell\) even on a Fourier mode indexed by \((k,\ell)\in\mathbb Z^2\). For nonconstant such modes, the first possible eigenvalues of \(-\Delta_\Sigma\) are \(1/r^2+1/s^2,\ 4/r^2,\ 4/s^2\), each at least the Jacobi potential \(|A|^2+2=1/r^2+1/s^2\). Volume preservation is the zero-mean condition. 

Use Viana's vectors \(\Phi_{a,b}=-\langle x,a\rangle x+\langle N,a\rangle N+\langle x,b\rangle N\) and function \(F(\phi,a,\beta)=I(\Phi_{a,\beta\phi(a)},\Phi_{a,\beta\phi(a)})\) on \(SO(4)\times S^3\times\mathbb R\). Let \(a=e_1\); let \(\phi\) be the plane rotation sending \(e_1\) to \(e_2\); set \(\beta=0\). Write \(A_\Sigma\) for the surface area. The integrated balance matrix at zero parameter is
\[
 S:=\int_\Sigma(NN^\top-xx^\top)\,d\Sigma
   =\frac{A_\Sigma}{2}(s^2-r^2)\operatorname{diag}(1,1,-1,-1) .
\]
Thus \(\int_\Sigma\Phi_{a,0}=Sa\ne0\), and nevertheless the point is critical:

* At \(\beta=0\), F is independent of \(\phi\).
* At \(\beta=0\), Lemma 4.1 gives \(F=(|A|^2-2)a^\top S a\), so its tangent derivative in \(a\) vanishes at the eigenvector \(e_1\).
* The \(\beta\)-derivative from (4.2) is \(-2nH\,(\phi a)^\top S a=0\) because \(\phi a=e_2\).

Consequently the last inference in the zero-\(\beta\) argument does not follow and cannot hold for every critical point even among bona fide stable surfaces. Criticality at one \(\phi\) does not imply criticality in \(\beta\) after changing \(\phi\). The \(\beta\ne0\) argument is untouched. To validate this proof route, one must produce a balanced zero of the index form by another argument, show that the specific min-max critical point is balanced despite this example, or check a corrected published proof. This result alone says nothing about whether a fix or a separate proof exists.

**Internal check.** Stability cold-read against the arXiv v2 formulas, independently replayed all three critical derivatives and verified the first allowed even eigenvalues (4.5, 12, and 6) against the potential 4.5.