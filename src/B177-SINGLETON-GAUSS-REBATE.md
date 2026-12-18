# B177. A local Gauss rebate by using the actual singleton curvature

**Scope.** Use V93 at \(w=1,k=2\) on a compact smooth convex Gaussian stationary boundary. This changes no comparison field, scalar expense, or drift. It lowers the needed K contribution in a low-curvature singleton direction only. No uniform mixed-support derivative sign is asserted here.

Write \(C_{ijk}=\nabla_i A_{jk}\) in a principal frame, \(t_i=A_{ii}/s,\ s=|A|\), and
\[
 K_i=C_{iii}^2+3\sum_{j\ne i} C_{ijj}^2
       -\left(t_i C_{iii}+\sum_{j\ne i}t_j C_{ijj}\right)^2\ge0 .
\]
The remaining \(K_{\rm dist}\ge0\) is the sum of the squares of the all-distinct components with multiplicity. Indeed each triply symmetric component of type \(ijj\) with \(i\ne j\) occurs exactly three times, and \(\partial_i s=\sum_j t_j C_{ijj}\). Thus \(K=K_{\rm dist}+\sum_iK_i\).

In V93's integration \(E G=-E\mathcal P\), examine its **pointwise** singleton proof, after the integration identity is already established. For every \(0\le t_i\le.34\) the same proof works with \(c=.58\), using the same off-axis range \(0\le r\le\sqrt{1-t_i^2}\). This changes no hypotheses for any higher singleton or all-distinct term, where \(c=.62\) remains valid. Therefore
\[
 E G\le E\left[.62K_{\rm dist}
   +\sum_{t_i\le .34}.58K_i+\sum_{t_i>.34}.62K_i\right].                \tag{B177.1}
\]
There is no differentiation of the slot-wise c. The expression is also unambiguous for purposes of this inequality at repeated principal curvatures: choose any measurable principal frame, apply the tested estimate in that frame, and integrate the equality/inequality for the resulting measurable integrand. No derivative of the chosen frame is taken; \(C\) is the covariant tensor. At \(s=0\) use the usual V93 convention/approximation, or strict convexity when already available.

Here is a small exact scalar check of the stronger corner statement. Use V93's \(a,e,g,L,R\) with \(c=.58,k=2\), \(z=w^2/(1+w^2)\), \(h=w/(1+w^2)\). (Here w is merely a scalar substitution, not the V93 radial weight.) Through \(t_i=.34\), \(w\le .362\). Multiply the four corner linear sign conditions \(L\pm a,\ R\pm(a+2eh+g(1-z))\) by \((1+w^2)^3\), and the mixed squared sign \(LR-(a+eh)^2\) by \((1+w^2)^6\). On four equal rational subintervals of \([0,.362]\) all degree-6 or degree-12 Bernstein coefficients are positive. Their lower bounds, in the V93 order \(L-a,L+a,R-\cdots,R+\cdots,LR-\cdots\), are \(.00556,3.31,.159,3.31,.531\). The companion computes only these five explicit coefficients minima.

For B168's single \(.006K+(.012+.03475)G\) integrated demand, the required pointwise K payment is consequently \(.033115 K_i\) on \(t_i\le.34\), and \(.034985 K_i\) (or the existing .035) on the other slots, including all-distinct. One can use the safely rounded .0332 on the low slots. The G allowance is **the same one as before**, including the separate .012 used in the signed row; nothing new is added to it. This supports a new replay of the low-slot seam obstruction, not a claim of verification with an untested global decrease from .035.

## Direct analytic version (also gives a stronger very-low-slot rate)

The corner checks have an elementary proof on the two rectangles \((c,t_{\max})=(.58,.34),(.55,.25)\). In fact
\[
a=1+c-z+z(1-z)^2/c,\qquad e=1+h^2/c,\qquad
L-a=2c-1-z(1-z)^2/c .
\]
Since \(z(1-z)^2\) increases through \(z=1/3\), \(L-a>0\) in both claimed ranges: compare at \(z=.34^2,.25^2\) with \(c(2c-1)=.0928,.055\), respectively. In these ranges \(L>1.58,\ e<1.22,\ h\le.34,\ a>0,\ z\le.1156,\ c\ge.55\). Hence
\[
\begin{aligned}
R-a-2eh-gp&=L-a +(4-2e-zh/c)h\ge0,\\
LR-(a+eh)^2
 &=(L-a)(L+a)+(4L-2ae-e^2h)h\\
 &\ge(L-a)(L+a)+[(4-2e)L-e^2h]h\ge0 .
\end{aligned}
\]
The opposite-sign corners are immediate. This proves both rates without the companion. On \(t_i\le.25\) one may therefore use \(.006+.04675(.55)=.0317125\), or round up to .03172, again in this singleton only. This two-rate refinement does not change the integrated G ledger or substitute for a final sign check with the full local field. The analytic simplification was independently identified from V93; the \(.58\) corner replay above was independently checked by Variations.
