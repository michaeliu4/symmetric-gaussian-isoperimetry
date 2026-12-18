# Scalar all-rank diagram audit

17 December 2026. Scope: the scalar inputs used by `global.md`, `global.tex` and `pressure-bridge.md`. This is a new mathematical check of the rank comparison, its imported special-function identities and its unbounded-rank endpoints. It does not assume any Gaussian or projective classification. It proves facts about the **candidate envelope J**, not equality of the unknown isoperimetric profile I with J.

## Verdict

**PASS, with the endpoint and transversality completions below made explicit.** The proof in `reports/scalar-inputs/ranks.tex` and its now-separated `order.tex` establishes the ordered integer-rank diagram. The older `src/RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT.md` §2 gives another valid version of its auxiliary Gamma bounds. Neither its projective §1 nor its balanced-projective §3 is an input to this verdict.

The existing scalar statements should be augmented before they are used as the complete interface to `global.tex`. They do not explicitly state transverse crossings, the orientation of the resulting derivative jumps, or a uniform-in-mass large-rank density/derivative limit. These are not new obstructions: §§2 and 5 below prove all three, including arbitrarily large ranks and mass sequences approaching one half. No finite-rank check can replace that endpoint argument.

The following exact inputs are now justified:

- The integer adjacent crossings satisfy `1 > tau_1 > tau_2 > ... > 1/2`, with limit `1/2`. At `tau_k`, only ranks k and k+1 attain J. Rank k+1 wins on the immediately adjacent left interval, and k wins on the right.
- Each crossing is transverse: `j_k'(tau_k) < j_(k+1)'(tau_k)`, equivalently `b_k(tau_k) > b_(k+1)(tau_k)` for the positive candidate pressure `b_k = -j_k'`.
- J is continuous and strictly concave on `[1/2,1)`, strictly decreasing off half. Its derivative jumps **downward** as mass increases through a knot. Candidate pressure therefore jumps upward.
- `J(1/2)=1/sqrt(pi)`, and no finite rank attains this candidate half infimum. The right derivative of J at half is zero. Every value in every completed candidate-pressure segment tends to zero as mass decreases to half.
- On every compact mass interval inside `(0,1)`, uniformly as real k tends to infinity,
  
  `j_k(m) -> exp(-Phi^{-1}(m)^2/2)/sqrt(pi)` and
  `j_k'(m) -> -sqrt(2) Phi^{-1}(m)`.

The stronger S98s inequalities involving `1/sqrt(k)`, `.413/k`, and the spread `.17 k^(-3/2)` are separately established in `pressure-bridge.md`. This report verifies their scalar-diagram prerequisite and their cited inverse-branch normalization. It does not relabel those numerical pressure inequalities as consequences of single crossing alone.

## 1. Files and validation

Read as mathematical inputs:

- `reports/global.md`, `global.tex`, and `pressure-bridge.md`;
- `src/RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT.md`, especially §2;
- `reports/scalar-inputs/ranks.tex` and `reports/scalar-inputs/order.tex`. The latter now contains the original moving-rank proof and finite table. Reading `ranks.tex` alone would miss its main proof.

The replay is `replays/scalar/check.py`. It checks the inverse-branch differential identity, its comparison polynomial, the local series coefficients, all rounded inequalities in the moving-rank continuation, the eight small-rank table rows, and the rank-four endpoint. Polynomial inequalities are checked on their **whole rational intervals**, using Bernstein coefficients or explicit monotonic endpoint bounds. These are not tests at finitely many ranks. The continuum proof and the limiting argument are supplied below. The replay prints SHA-256 hashes of its three source inputs, and uses Python 3 with SymPy 1.14.0; its finite table checks use exact `fractions.Fraction` arithmetic. The captured replay output is `replays/scalar/output.txt`.

No manuscript, accepted claim, review copy, or file belonging to another auditor was changed. Only this report and the assigned scalar replay directory were written.

## 2. Single crossing is nondegenerate, and its pressure sign is correct

For real `1 <= k < l`, let

\[
 h(m)=R_l(m)-R_k(m).
\]

The Gamma convolution identity gives `h>0`: a Gamma variable of shape `l/2` is the sum of an independent shape-`k/2` variable and a strictly positive Gamma variable. This convolution follows directly by substituting `t=xs` in the convolution integral and evaluating the beta integral. Both quantiles tend to zero at mass zero. At mass one, for any fixed `a>0`,

\[
 \rho_l(y+a)/\rho_k(y)\longrightarrow0.
\]

Eventually the same pointwise inequality holds for every integration variable at least y, so the corresponding tail inequality gives `0<h(m)<a` near mass one. Thus h tends to zero at both ends and attains a positive maximum in the interior.

At a stationary point put `x=R_k(m)` and `a=h(m)`. Define

\[
 H(y)=F_l(y+a)-F_k(y),\qquad q(y)=\rho_l(y+a)/\rho_k(y).
\]

Then `H(x)=H'(x)=0`, and

\[
 (\log q)'={l-1\over y+a}-{k-1\over y}-a.
\]

Multiplication by `y(y+a)` produces a quadratic with negative leading coefficient and nonpositive constant term. Its positive region, if any, is a single interval. Therefore q can only decrease, increase, decrease. At a root `q=1` on the first decreasing portion, integration from `H(0)=F_l(a)>0` makes H positive. On the final decreasing portion, integration backward from zero at infinity makes H positive. The same argument excludes the endpoints of those portions. A simultaneous zero of H and H' must therefore have `q'(x)>0`.

Write `j=j_k(m)=j_l(m)>0` at this crossing. Direct differentiation, retaining the parameter m, gives

\[
 h''(m)={\rho_k'(x)-\rho_l'(x+a)\over j^3}
       =-{q'(x)\over j^2}<0.
\]

Every stationary point is thus a nondegenerate strict maximum. There can be only one: after a maximum the derivative is negative and could not become positive before another maximum without an intervening stationary point that is not a maximum. This proves the single-crossing assertion and its direction, since

\[
 h'=1/j_l-1/j_k.
\]

For later use, the same computation proves the important extra identity

\[
 j_k'(m)-j_l'(m)=j^2h''(m)=-q'(x)<0.                 \tag{S1}
\]

This is transversality, not just a change of sign. Consequently at an adjacent knot

\[
 b_{k+1}(\tau_k)<b_k(\tau_k),\qquad b_i=-j_i'.      \tag{S2}
\]

The smaller-rank density is larger before its crossing and smaller afterwards. This remains valid for k=1: the nonzero endpoint density causes no failure in the shifted-density argument.

## 3. The auxiliary Gamma proof closes for every real k >= 4

### 3.1 Direct proof of the inverse-branch estimate

The current appendix has a useful advantage over the older source: its elementary proof gives

\[
 0<\xi'(r)\le c_0={8\over135},\qquad
 \xi'(r)\ge c_0(1-r/3),\qquad r\ge0,                \tag{S3}
\]

without importing the more elaborate mixing representation. I checked the algebra and the comparison at the singular initial point.

Let `w=(t_+-t_-)/2`, `h=w coth(w)-1`, `v=(w^2-h^2)/h=3-g`. Then

\[
 e^{t_\pm}=w(\coth w\pm1),\quad
 r=h+\log(\sinh w/w),\quad \xi=2/v.
\]

The inequality `v>2` is exactly `1-w^2/sinh^2(w)>0` after multiplication by h. For `v<3`, the required numerator is

\[
 w^2+w\sinh w\cosh w-2\sinh^2w.
\]

Its coefficients of degrees two and four vanish, and the coefficient of `w^(2n)` for `n>=3` is `2^(2n-2)(2n-4)/(2n)!>0`. This proves `2<v<3` for every `w>0`, not just near zero. Moreover `dr/dh=v/(v-1)>=3/2`, so `r>=3h/2`.

The replay verifies exactly the differential equation for `Y=d xi/dr`,

\[
 (2-g)h\dot Y={4(2-g)(1-g)\over(3-g)^3}
                -(5+4gh/(3-g))Y.                  \tag{S4}
\]

The forcing is positive and at most `8/27=5c_0` on `0<g<1`, while the coefficient of Y is at least 5. Since `Y(0)=c_0`, first crossing gives `0<Y<=c_0`. The formula `Y=2(v-1) dot(g)/v^3` gives `dot(g)<=27c_0/4=2/5`, so `g<=2h/5`.

For `0<=h<=2`, substitute the comparison function `c_0(1-h/2)` into (S4). The residual decreases with g, so it suffices to set `g=2h/5`. Multiplication by `(3-g)^3` yields exactly the polynomial printed in the appendix. The replay certifies

\[
 \text{residual}\,(3-g)^3
 \ge h(4-3.2h+.77h^2)\ge0
 \quad(0\le h\le2).
\]

For explicit endpoint control, the final quadratic is decreasing on `[0,2]` and equals `.68` at 2. On an interval where Y lay below the comparison function, their difference would have positive derivative, by the residual inequality and the positive coefficient of Y. A continuous difference starting at zero cannot have such a negative interval. This supplies the otherwise easy-to-miss justification at `h=0`. For `h>2`, the target lower bound in (S3) is nonpositive because `r>=3h/2>3`. This proves (S3) globally.

### 3.2 Baseline data, with explicit uniform ranges

The logged unit-rate Gamma variable has density

\[
 x f_x(x)e^{-x(e^t-1-t)}.
\]

Subtracting the integrals on the positive and negative branches, then changing variable `s=xr`, gives

\[
 W={G_x(x)-1/2\over f_x(x)}
   ={1\over2}\int_0^\infty e^{-s}\xi(s/x)\,ds.
\]

There is no approximation in this identity. With `u=k^(-1/2)`, `z=u^2`, and `x=1/(2z)`, it gives `b=AuW` as in the manuscript. From (S3),

\[
 i!c_0[1-\tfrac23(i+1)z]\le h_i\le i!c_0.
\]

The change of variables in `h_1` justifies differentiating it without any unproved bound on higher derivatives of xi, and gives `z(h_1)_z=h_2-2h_1`. The identities for beta and beta_z then follow by the chain rule.

Binet's positive-real integral gives `A=exp(-R(x))`, where R is the Stirling remainder. The partial-fraction identity for coth yields

\[
 {B(y)\over y}=2\sum_{j\ge1}{1\over y^2+4\pi^2j^2}.
\]

This is decreasing, and its tangent and value at `y^2=0` give `1/12-y^2/720 <= B(y)/y <= 1/12`. All differentiations are justified by the exponentially weighted positive integral, locally uniformly for positive u. These identities were checked against the primary formulas. [DLMF, Binet's formula](https://dlmf.nist.gov/5.9.E10_2), [DLMF, partial fractions for coth](https://dlmf.nist.gov/4.36.E3).

On the **whole interval** `0<z<=1/4`, the resulting bounds are

\[
 .325\le L\le1/3,\quad L_z\le0,\quad .95<A\le1,
\]

\[
 1/3<\beta\le1/3+.0695z,\quad
 0<\varepsilon<.103z,\quad \beta_z\ge-5/81>-.086.  \tag{S5}
\]

For example, `A>=exp(-z/6)>=1-z/6>=23/24>.95`. For the last estimate use

\[
 \beta_z\ge4c_0(1-2z)-(1+z/3)c_0-(1/3+c_0z)/3,
\]

whose minimum on `[0,1/4]` is exactly `-5/81`. The replay checks all the rational margins, including the strict positivity of `(beta-1/3)/z` over this interval. The stronger `-5/81` bound confirms the current source's correction; the weaker `-.086` is sufficient everywhere below.

### 3.3 Moving-rank continuation

Partial derivatives in u here hold rescaled mass t fixed. Total differentiation on the reference curve `t=b(u)` is `partial_u+A beta partial_t`. Keeping these distinct gives exactly

\[
 Z_t=D^{-1},\quad D_t=Q(u,Z)=-2Z+{u(Z^2-1)\over1+uZ},
\]

and, on that curve,

\[
 D_u=Au\varepsilon>0,\quad D_{ut}=-[1-(2-z)\beta]<-1/3,
\]

\[
 D_{uu}=A[(1-zL)\varepsilon+2z(\beta_z-L_z)
                  +(1-(2-z)\beta)\beta]>.064.
\]

The continuation interval `b<=t<=b+.31u^3` is inside the mass domain. Its upper endpoint is at most `.5(1/3+c_0/4)+.31/8<.213`, well below `sqrt(pi)/2`.

Until any possible first contact with `.92`, integrating `Z_t=1/D` and `D_t>=-u-2Z` gives

\[
 D\ge .95-.31u^4-{.31^2\over.92}u^6>.92,
 \qquad 0\le Z\le(.31/.92)u^3<.34u^3.
\]

Thus no such contact exists. Maintain `D_{ut}<-1/3`, `D_{uu}>0`, and `D_u>=0` up to their first failure or the right endpoint. The displayed derivative integrals in the source then give

\[
 \beta\le-Z_u<1/3+.072z<.352,\qquad Z_{uu}<.183u.
\]

The exact derivatives of Q are checked symbolically in the replay. They yield

\[
 D_{ut}\le-1+(.34^2/16+.68/4)z
                 +(2-z)(1/3+.072z)<-1/3
\]

for every `0<z<=1/4`: after division by z the strict margin has positive Bernstein coefficients on the closed interval. They also give

\[
 D_{uut}>-1.9u,\qquad
 D_{uu}>.064-1.9\cdot.31u^4>0.
\]

No derivative inequality can fail. Finally `.31/3-.103=1/3000>0` forces a first zero of `D_u` strictly before the right endpoint. The implicit function theorem gives `theta'(u)=-D_{uu}/D_{ut}>0` for every `0<u<=1/2`, with the endpoint understood by restriction from its smooth local extension. This is a proof for unbounded real ranks, since arbitrarily small positive u are included.

### 3.4 Global minimum and the integer ordering

For fixed u, nearby finite differences in rank have one sign change by §2. Their signs near `theta(u)` are fixed by `D_ut<0`; passage to the limit gives `D_u>=0` below theta and `D_u<=0` above theta. Since theta is increasing, at `t=theta(u_0)` the function `D(u,t)` is nonincreasing for `u<u_0` and nondecreasing for `u>u_0`. The strict local second derivative excludes equality at any remote rank by this monotonicity. The endpoint `u_0=1/2` follows one-sidedly. No assertion about an attained minimum at `u=0` is used.

The eight finite table rows are reproduced by exact rational exponential Taylor bounds of degrees 17 and 18. Both stronger CDF margins of `.000002` pass in every row. The replay also proves the stated `m_4<.616` endpoint using rational bounds, rather than a floating-point evaluation.

The table gives the first three crossing separations, while the rank-four witness gives `m_4>tau_4`. For every integer `k>=5`, the unique real-rank witness `m_k` gives

\[
 \tau_{k-1}>m_k>\tau_k.
\]

Each `m_k>1/2`, and `m_k->1/2` from `b=AuW` and `theta-b=O(u^3)`. In particular, using both neighboring witnesses,

\[
 m_{k+1}<\tau_k<m_k\quad(k\ge4),
\]

so every crossing is above half and their limit is half. This argument treats all integers, with no terminal rank. Chaining the strict adjacent comparisons proves the complete candidate order and shows that precisely the two adjacent ranks tie at each knot. The all-rank infimum is attained at a finite rank for every mass strictly above half.

## 4. Imported facts in the older source

The older manuscript's §2 uses Berg–Pedersen's positive mixing integral instead of (S3). Its argument shift is correct: its xi(r) is the journal's xi(1+r). The journal gives the endpoint value and derivative, monotonicity/concavity, and the positive representation in Propositions 3.1, 3.2 and 5.8. These are statements about one-variable inverse branches, not an isoperimetric classification. [Berg–Pedersen, published article, pp. 67–68 and 81–82](https://archive.intlpress.com/site/pub/files/_fulltext/journals/maa/2006/0013/0001/MAA-2006-0013-0001-a004.pdf).

Differentiating that integral at exponential variable `e^(1+r)` and normalizing at r=0 gives the probability average in the older source,

\[
 {\xi'(r)\over c_0}
 =\mathbb E{e^r\over[1+V(e^r-1)]^2},\qquad 0<V<1.
\]

The weight before normalization is `e w h'(w)/(e+w)^2 dw` and `V=e/(e+w)`, so no Jacobian or factor of e is missing. The replay independently expands the elementary w parametrization and obtains `xi''(0)/c_0=-2/21`. Hence `E V=23/42`, as required by the Jensen calculation. The older source's exponential lower bounds give its three rounded moment bounds at the worst endpoint `z=1/4`. The replay certifies all three using degree-11 lower Taylor bounds for the exponential. They agree with, but are not needed in, the direct route audited in §3.

The Gamma median bound in `ranks.tex` likewise has a complete direct proof in `order.tex`. For `x=n/2>=1`, (S3) gives `1/3<W<=1/3+4/(135x)`. The two elementary logarithm estimates in that proof bound the removed CDF mass at the proposed two radii and bracket the median. Thus the numerical interval `n-2/3<t_n<n exp(-2/(3n))` does not rely on an unchecked theorem number. Keep the current unnumbered Berg–Pedersen citation: the preprint and journal numbering differ.

## 5. Required unbounded-rank endpoint completion

Here is a proof that avoids importing a central limit theorem or any geometric result. It also covers varying masses, which a statement only at the fixed mass one half would not do.

Let

\[
 p_k(s)=\rho_k(\sqrt{k}+s)\,\mathbf1_{\{s>-\sqrt{k}\}}.
\]

These are probability densities on the real line for every real `k>=1`. Binet's formula gives

\[
 \sqrt\pi\,\rho_k(\sqrt{k})=\exp[-\mathcal R(k/2)]\longrightarrow1.
\]

For s in any fixed bounded interval,

\[
 \log{\rho_k(\sqrt{k}+s)\over\rho_k(\sqrt{k})}
 =(k-1)\log(1+s/\sqrt{k})-s\sqrt{k}-s^2/2
 \longrightarrow-s^2                                             \tag{S6}
\]

uniformly, by Taylor's formula with a uniform remainder. Thus `p_k(s)->p_infinity(s)=e^(-s^2)/sqrt(pi)` locally uniformly. This also gives convergence in L1: `min(p_k,p_infinity)` converges pointwise to `p_infinity` and is dominated by that density, so its integral tends to one. Since both full integrals are one,

\[
 \int|p_k-p_\infty|=2-2\int\min(p_k,p_\infty)\longrightarrow0.
\]

Consequently the centered distribution functions converge uniformly on the whole real line. Their quantiles converge uniformly on every compact mass interval `K subset (0,1)`, because the limiting distribution function `Phi(sqrt(2)s)` is continuous and strictly increasing. In particular,

\[
 s_k(m):=R_k(m)-\sqrt{k}
 \longrightarrow {\Phi^{-1}(m)\over\sqrt2}
 \quad\hbox{uniformly for }m\in K.                                \tag{S7}
\]

Evaluation of the locally uniform densities at these uniformly bounded quantiles proves

\[
 j_k(m)\longrightarrow j_\infty(m)
       ={e^{-\Phi^{-1}(m)^2/2}\over\sqrt\pi}.                      \tag{S8}
\]

No differentiation of a weak limit is used. The exact derivative formula is

\[
 j_k'(m)={k-1\over R_k(m)}-R_k(m)
        =-2s_k(m)-{1-s_k(m)^2\over\sqrt{k}+s_k(m)}.
\]

Together with (S7), this proves locally uniform convergence

\[
 j_k'(m)\longrightarrow-\sqrt2\,\Phi^{-1}(m).                     \tag{S9}
\]

This is indeed the derivative of (S8), since `Phi'(z)=e^(-z^2/2)/sqrt(2pi)`. Both (S8) and (S9) apply to arbitrary sequences `k_i->infinity`, `m_i->m_0 in (0,1)`, including `m_0=1/2`. There is no assumption that the rates at which k and m vary are related.

At half, the already proved crossing diagram gives `j_k(1/2)>j_(k+1)(1/2)` for every integer k. Equation (S8) gives their limit `c=1/sqrt(pi)`. Hence

\[
 J(1/2)=\inf_{k\in\mathbb N}j_k(1/2)=c,
 \qquad j_k(1/2)>c\quad\hbox{for every finite }k.                  \tag{S10}
\]

For masses decreasing to half, every winning rank tends to infinity: for any finite K, all such masses eventually lie below `tau_K`, where no rank at most K wins. Equations (S8)–(S9) therefore imply

\[
 J(m)\longrightarrow c,\qquad
 -J'_-(m)\longrightarrow0,\qquad -J'_+(m)\longrightarrow0
 \quad(m\downarrow1/2).                                          \tag{S11}
\]

At a knot the two one-sided slopes are exactly the two adjacent branch derivatives, so their whole completed pressure segment tends to zero as well. This is the precise endpoint assertion used to exclude a maximum at the lower hazard endpoint in `global.tex`.

## 6. Concavity and the exact candidate interface

For each finite integer k,

\[
 j_k''(m)=-{1+(k-1)/R_k(m)^2\over j_k(m)}<0.                       \tag{S12}
\]

For k>=2 the median bound gives `R_k(1/2)^2>k-2/3>k-1`; for k=1 the derivative is simply `-R_1`. Thus `j_k'<0` at and above half for every integer k. On each winning interval the candidate pressure `b_k=-j_k'` is positive and increasing.

The comparison with complemented cylinders is also scalar. For k>1, let `E(m)=j_k(1-m)-j_k(m)` on `[1/2,1]`. It vanishes at both endpoints. At a nonpositive interior minimum, `R_k(1-m)<R_k(m)` and `j_k(1-m)<=j_k(m)`, so (S12) gives `E''(m)<0`, a contradiction. For k=1 the assertion follows from strict decrease of j_1. Thus `j_k(m)<j_k(1-m)` for `m>1/2`, and the chosen larger-side cylinders are the correct candidates.

On compact intervals strictly above half there are only finitely many knots. At a knot tau_k the left branch is k+1 and the right branch is k. Equation (S1) says precisely that the derivative jumps downward. It follows that J is concave there. It is strictly concave because every nonempty interval contains a nonempty analytic branch interval where (S12) is strict. The continuity supplied by (S11) extends concavity to the endpoint half. The pressure limit in (S11) implies the one-sided derivative `J'_+(1/2)=0`; equivalently, bound a secant from half by neighboring one-sided slopes and let the upper endpoint tend to half.

At each knot the completed candidate-pressure interval is therefore

\[
 [-J'_-(\tau_k),-J'_+(\tau_k)]
   =[b_{k+1}(\tau_k),b_k(\tau_k)],                                \tag{S13}
\]

with strict separation of its endpoints. This verifies the candidate orientation used in both the maximizing-contact argument and the rank-eight continuation in `pressure-bridge.md`.

In particular at `M=tau_7`, candidate pressure on the approach from the left is `b_8(M)`, not `b_7(M)`. The latter is larger and belongs to the right derivative. The former is the correct cap for candidate pressures on `[1/2,M)`; the completed segment *at M itself* also contains the larger endpoint `b_7(M)`. Statements claiming the entire completed candidate graph on the closed interval has upper bound `b_8(M)` must either truncate the final segment at that endpoint or exclude the final vertical segment. Interior comparisons and the rank-eight extension in the supplied reports use the correct endpoint. This is a domain qualification, not a change in the order.

## 7. Necessary wording and scope repairs

1. Add (S1) or its pressure consequence explicitly when calling the crossings transverse. A sign-changing crossing alone would not justify that word; the source's stronger `h''<0` supplies it.
2. Add the uniform density/derivative argument (S6)–(S11), or cite this proved scalar lemma. A fixed-half scalar limit alone does not justify the completed-pressure limit for an unbounded sequence of winning ranks.
3. Preserve the integer qualifier in the ordering theorem. Real k is an auxiliary interpolation in its proof. The proof does not assert monotonicity of `tau_k` as a continuous function of arbitrary real k.
4. If a bound is stated on a completed graph ending at `M=tau_7`, specify whether its final vertical segment is retained. The upper endpoint `b_7(M)` is larger than `b_8(M)`.
5. Do not use (S10) as the conclusion `I(1/2)=c`. We have proved the candidate half value and nonattainment by finite cylinders. The actual dimension-free profile can only be identified by the independent geometric and certificate arguments.
6. Do not import the older source's first Scope assertion or §§1/3 through a citation to its scalar §2. Their projective classification premise is not used anywhere in this audit.

No unresolved scalar obstruction remains for the diagram prerequisite of the supplied contact and pressure-bridge modules. The outer equality interval, its rank-seven/eight numerical anchor, the stronger S98s pressure gates, and the actual-profile hypotheses remain the separately owned modules identified in those reports.
