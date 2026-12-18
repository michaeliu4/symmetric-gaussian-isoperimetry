# V238 trace correction: complete early k=9,10 consumer check

17 December 2026. Sources: frozen `src/` at `base-edition`. This follow-up owns only this report.

**Verdict.** The trace identity asserted after (238.1) is false as printed. The following correction is algebraically correct. Retaining the previously discarded nonnegative term from V238 §1 repairs **every affected early k=9,10 comparison**, including G286/G287, not merely the three named final packets. Twenty exact rational whole-rectangle controls, derived below, prove the corrected residual dominates the previously certified residual. The least normalized reserve is greater than `462414/1000000`. No existing dual coefficient or local interval needs changing.

This corrects a substantive omission missed in my earlier `earlylow.md` audit. Its pass for these comparisons must be read with the repair in this report. The repair does not establish the separate shared geometric or variational foundations, and it has not yet been inserted into the frozen source or draft manuscript.

## 1. Direct matrix derivation

Use V231/T229 conventions, with symmetric positive-definite `F,Σ`, symmetric `N,C`, and

\[
 C=N-F\Sigma^{-1}F\succeq0,\qquad
 \Delta=N-aF,\qquad M=F\Sigma^{-1},\qquad
 c_* =\operatorname{tr}C,\quad
 m_1=\operatorname{tr}(CF\Sigma^{-1}),\quad
 Q_C=\operatorname{tr}(CF^{-1}C)\ge0.
\]

The trace normalizations are `tr N=1`, `tr F=1/a`, and

\[
 \Gamma/b=\operatorname{tr}(\Delta F^{-1}\Delta)
          =\operatorname{tr}(NF^{-1}N)-a.
\]

Since `(N-C)F^{-1}=M`,

\[
 \begin{aligned}
 \operatorname{tr}(M\Delta)
 &=\operatorname{tr}(NF^{-1}\Delta)-\operatorname{tr}(CF^{-1}\Delta)\\
 &=\Gamma/b-\operatorname{tr}(CF^{-1}N)+a c_*\\
 &=\Gamma/b+a c_*-m_1-Q_C.                         \tag{1}
 \end{aligned}
\]

The last step uses `N=FΣ^{-1}F+C` and

\[
 \operatorname{tr}(C\Sigma^{-1}F)
 =\operatorname{tr}((C\Sigma^{-1}F)^\top)
 =\operatorname{tr}(F\Sigma^{-1}C)=m_1.
\]

Thus it uses transpose and cyclic trace for constant matrices, not commutation. Also `Q_C=||F^{-1/2}C||_HS²`, so its sign is fixed without a curvature estimate. Equation (1) agrees with V231.2 before its further expansion; the omission occurs in V238 §2's expansion of `tr(CF^{-1}Δ)`.

For a simple algebraic check, take two-dimensional matrices `a=b=1`, `F=N=I/2`, `Σ=I`. Then `Δ=0`, `C=I/4`, `Γ=0`, `c_*=1/2`, `m_1=1/4`, `Q_C=1/4`. The printed formula incorrectly yields `1/4`, whereas (1) gives the actual trace zero. This is an algebraic diagnostic, not a claimed stationary-body example.

## 2. Exact changes to the two sides

The boxed identity (238.1), while its trace remains unexpanded, is unchanged. To verify its structure, put `H_j=H-(B+j)P`, where here **B=ab**, and use the two original correlations

\[
 EPf=\operatorname{tr}(M\Delta)-\xi/a,
 \qquad E(H-BP)f=2a(c_*+j_{\rm corr}).
\]

The `ν·u_*` correction in `F_j` cancels `j_corr`, while `EH²=2S+Bh`. Hence

\[
 EH_jF_j
 =2ac_*-j\operatorname{tr}(M\Delta)
   +\left(j/a+2a/(B+j)\right)\xi-(2S-jh)/a.
\]

Inserting (1) adds exactly **`+j Q_C`** to the expression obtained with the false trace. The support square contains `+2ζ EH_jF_j` on the upper side, multiplied by its positive bid `κ`. Therefore the **lower** combined residual acquires the adverse correction

\[
                         -2\kappa\zeta j Q_C.                \tag{2}
\]

There is a compensating term in the same comparison. Let

\[
 J=NF^{-1},\qquad
 \mathcal R=Z-N+bNF^{-1}N\succeq\sigma C,
 \qquad \operatorname{Sym}(J)\succeq gbI.
\]

The exact angular expansion used in V233/T231 has the middle term `2 tr((J-aI)𝓡)/b`. Split it at `gbI`. Since the product trace against a symmetric matrix depends only on the symmetric part,

\[
 \begin{aligned}
 \operatorname{tr}((J-gbI)\mathcal R)
 &\ge \sigma\operatorname{tr}((J-gbI)C)\\
 &=\sigma\{m_1-gb m_0+Q_C\}.                     \tag{3}
 \end{aligned}
\]

The difference on the first line is the trace product of the two positive-semidefinite matrices `Sym(J)-gbI` and `𝓡-σC`. In the last line use `J=M+CF^{-1}`. Equation (3) is precisely V238 §1 *before* dropping `Q_C`.

If the angular lower comparison is taken `K` times, the favorable correction is

\[
                          \frac{2\sigma K}{b}Q_C.             \tag{4}
\]

The coefficient is **K, not K+χ**. The extra `χ` from bounding the variance in the tilted support square multiplies only the first angular moment `T_0`. It does not supply another copy of the middle cross term (3). Moreover T231's normal-column recovery uses the last residual square in the angular expansion; retaining (3) does not spend that square again. The variance bound `Var φ≤Γ-b²T_0` and the bound on `Var F_j` contain no use of the false trace conversion and are unchanged.

Let `P_old` denote the displayed lower residual whose signs were previously certified in the consumer. With **both** (2) and (4) retained, the necessary inequality is

\[
 0\ge P_{\rm old}
       +\frac{2\sigma}{b}\left(K-\frac{b\kappa\zeta j}{\sigma}\right)Q_C.
                                                               \tag{5}
\]

It therefore suffices to prove positivity of the bracket. If that holds, dropping the net nonnegative term recovers exactly the previously certified inequality `0≥P_old`, and its positive lower bound is still contradictory. This argument is uniform when any residual tends to zero; `Q_C=0` simply leaves the old residual.

## 3. Whole-rectangle bounds for the new coefficient

All quantities in this section are the scalar dual parameters of the cited consumer; they are not pointwise changes to the boundary fields. The archived parameter rows have `a≥a_0>0`, `b≥l>0`, `j,q_0,t,A_*>0` where applicable.

### Ordinary S99u

Its definitions are

\[
 C_0=2(z+\beta),\qquad
 \kappa=\frac{c}{2abC_0},\qquad
 \zeta=\frac{\sigma q_0}{j/a+2a/(B+j)}.
\]

Consequently, throughout the whole rectangle,

\[
 \frac{b\kappa\zeta j}{\sigma}
 =\frac{cq_0}{4(z+\beta)}
   \frac{j(B+j)}{j(B+j)+2a^2}
 <\frac{cq_0}{4(z+\beta)}.                     \tag{6}
\]

Here `K=1.50` or `1.991`, exactly the coefficient used in S99u's row; no stronger unrounded coefficient is assumed.

### S99w, R236, G286 and G287

Their common definitions, allowing the R236 trace remainder, are

\[
 \begin{aligned}
 C_0&=2t(z+\beta)+R_0,&R_0&=2z+2\alpha+\alpha^2>0,\\
 \kappa&=\frac{u_{\rm tr}+c/(2ab)-A_*\tau^2}{C_0},&
 \zeta&=\frac{\sigma t q_0}{j/a+2a/(B+j)},\\
 u_{\rm tr}&=\frac{\eta_{\rm tr}}{4\omega A_*a^2b^2}.&&
 \end{aligned}
\]

Both `R_0>0` and the stated positivity of the row parameters were independently checked as exact rational inequalities. The original dual checks already require `κ>0`. Dropping its negative `A_*τ²` term, using `C_0>2t(z+β)` and `ab≥a_0l`, gives the rigorous bound

\[
 \frac{b\kappa\zeta j}{\sigma}
 <U:=\frac{cq_0}{4(z+\beta)}
   +\frac{q_0\eta_{\rm tr}}
        {8\omega A_*a_0l(z+\beta)}.              \tag{7}
\]

The trace remainder is zero except in R236 rows 1 and 4, where it is `.00004`. Their second terms in (7) are respectively

\[
 \frac{88231562500000}{8144802732260644299}<.00001084,
 \qquad
 \frac{12018137500000000}{1027843336611722675457}<.00001170.
\]

Thus the argument does **not** rely on an approximate relative `10^-4` allowance.

For S99w and R236,

\[
 K=1+c-\frac{C_{\rm ang}}{4\omega A_*}.
\]

For G286 subtract also its exterior interpolation weight `o`. For G287 the actual coefficient is

\[
 K=1+c-\frac{C_{\rm ang}}{4\omega A_*}-o
     +d_g(2\psi-1.703b\psi^2),\qquad d_g\ge0.
\]

The last parenthesis is positive even at the row's upper pressure endpoint, so the smaller constant
`K_-=1+c-C_ang/(4ωA_*)-o` suffices. This is a weakening of a positive multiplier on the angular comparison, not a claim that the added spectral gain supplies an independent second copy of (3).

### Exact row results

The row numbering is that of each original companion script. Every displayed decimal below is a directed rational bound with denominator `10^6`, obtained by integer floor or ceiling. The loss bounds use (6) or (7), and the reserves mean `K-bκζj/σ` is **strictly greater** than the listed number, on the entire physical rectangle.

| Consumer | Row | k | Loss upper bound U | Positive normalized reserve |
|---|---:|---:|---:|---:|
|S99u|1|9|.069887|1.430113|
|S99u|2|9|.079290|1.911710|
|S99u|3|10|.061392|1.438608|
|S99u|4|10|.066211|1.924789|
|S99w|1|9|.094020|1.827162|
|S99w|2|9|.118038|2.204448|
|S99w|3|9|.108578|1.976789|
|S99w|4|10|.093730|1.933826|
|S99w|5|10|.126467|2.553297|
|S99w|6|10|.104039|2.048903|
|R236|1|9|.104231|1.785463|
|R236|2|9|.116908|1.999501|
|R236|3|9|.106458|1.836181|
|R236|4|10|.102172|1.780341|
|R236|5|10|.117062|2.037719|
|R236|6|10|.110022|2.051158|
|G286|1|9|.016505|.594484|
|G286|2|10|.013460|.550370|
|G287|1|9|.023154|.607097|
|G287|2|10|.012225|.462414|

The minimum exact reserve before downward rounding is approximately `.4624140421685369`. No discretization of a or b, matrix sampling, or numerical body is used in this check.

## 4. Scope at the two earliest ties

The six affected effective-dimension pairs are:

| k | Effective n | Tangent d | Affected argument and repair |
|---|---:|---:|---|
|9|13|12|G286/G287 short intervals and all R236 rows; retain (5)|
|9|14|13|S99w three successive witnesses; retain (5)|
|9|15|14|S99u two successive witnesses; retain (5)|
|10|14|13|G286/G287 short intervals and all R236 rows; retain (5)|
|10|15|14|S99w three successive witnesses; retain (5)|
|10|16|15|S99u two successive witnesses; retain (5)|

G286 and G287 matter even though the initial list names only the final R236 packet: they use the full V239 double-projection machinery on the lower a intervals. They have been included explicitly here. Their lower K values are the reason the minimum reserve comes from G287 rather than S99u/S99w.

Other early consumers do not introduce the adverse term (2):

- **S99p** (k9,n18 and k10,n19) uses V238 §1 only. Its witness is the one-column T229 projection, so the original deletion of the nonnegative Q_C term is harmless.
- **S99q** (k9,n17 and k10,n18) and **S99s** (k9,n16 and k10,n17) retain that §1 gain and tilt the support square only against the T231 normal-column function φ. They do not add V238's second projection q_0 u_* or its F_j quadratic; no trace conversion (1) enters. S99s's cited T234 input is only the signed covariance identity, not the double-projection construction.
- **S99n/S99o** use the earlier paired shell without the second V238 projection. The S99k/l/m high-dimensional routes also do not use it.
- **R333** imports only S99u's shifted angular covariance estimate (U.1), preceding the double-projection step. Thus the near-core S99z/V246–248 argument (k9,n11–12; k10,n11–13) does not inherit the false trace through that citation. Its separate reciprocal moving frame is not the M used here.
- **R234** similarly imports the preliminary ordinary covariance estimate from S99w, not its double projection; R329/R331/R332 are exterior comparisons. The prescribed-ten B237 bridge does not use this trace identity.

These statements follow by reading the consumer formulas, not by treating every citation to V238 as an affected use. The correction does not weaken any preceding feedback aperture: after retaining both terms, the same old positive residual is still a necessary contradiction in each step. Consequently the successive a and D ceilings remain justified in their original order.

## 5. Reproducible exact check (no source execution)

The following is the exact in-memory verification run for this report. It reads the literal parameter arrays from the five frozen scripts using `ast.literal_eval`, does **not** import or execute those scripts, and performs the independent bound (6)/(7) using `fractions.Fraction`. It writes nothing. Run from the root of the archive. Decimal literal rows are converted through their decimal strings, exactly as in the originals; string-valued rows are parsed directly.

```python
from fractions import Fraction as F
from pathlib import Path
import ast
src = Path('src')
def q(x): return F(str(x))
def literal(name, key):
    for v in ast.walk(ast.parse((src/name).read_text())):
        if isinstance(v, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == key for t in v.targets):
            return ast.literal_eval(v.value)
    raise ValueError((name, key))
def strings(name):
    for v in ast.parse((src/name).read_text()).body:
        if isinstance(v, ast.For) and isinstance(v.iter, ast.Call) \
           and getattr(v.iter.func, 'id', None) == 'enumerate':
            return ast.literal_eval(v.iter.args[0])
    raise ValueError(name)
out = []
def keep(name, row, k, K, loss):
    gap = K-loss
    assert gap > 0
    out.append((name,row,k,(loss*10**6).__ceil__(),
                (gap*10**6).__floor__(),gap))
for i,v in enumerate(literal('S99u.py','rows'),1):
    k=v[0]
    a0,a1,w,g,el,A,c,J0,J1,z,be,p0,eta,s,u,ga,da,db,phi,qq,j = map(q,v[1:])
    K=q('1.5' if c==1 else '1.991')
    assert min(a0,c,qq,j,z+be)>0
    keep('S99u',i,k,K,c*qq/(4*(z+be)))
for i,v in enumerate(literal('S99w.py','rows'),1):
    k=v[0]
    a0,a1,w,g,el,nu,m,ep,ev,shift,vr,z,be,j,p,c,A,s,u,al,t,rho,ga,th,qq,xi,tau,eta,da,db = map(q,v[1:])
    assert 2*z+2*al+al*al>0 and min(t,qq,j,A,tau)>0
    K=1+c-q('2.66')/(4*q('4.9')*A)
    keep('S99w',i,k,K,c*qq/(4*(z+be)))
for i,v in enumerate(literal('R236.py','data'),1):
    k,a0,a1,w,el,ep,m,nu,T,g,ev,vr,z,be,j,p,c,A,s,u,al,t,rho,ga,th,qq,xi,tau,eta,dummy,bal,da,db = map(F,v.split())
    special=(i-1)%3==0
    om=q('5.4' if special else '4.9')
    C=q('2.84' if special else '2.66')
    err=q('.00004') if special else F(0)
    l=q('.33492' if k==9 else '.31766')
    assert 2*z+2*al+al*al>0 and min(t,qq,j,A,tau)>0
    K=1+c-C/(4*om*A)
    loss=c*qq/(4*(z+be))+qq*err/(8*om*A*a0*l*(z+be))
    keep('R236',i,int(k),K,loss)
for name,om,C in [('G286','5.87','3.26'),('G287','6.82','3.78')]:
    for i,v in enumerate(strings(name+'.py'),1):
        v=list(map(F,v.split()))
        l,U,a0,a1,m,P,nu,g,cr,el,FF,GG,d0,Lm,z,be,j,p,c,A,s,u,al,t,rho,ga,th,qq,xi,tau,eta,o=v[:32]
        assert 2*z+2*al+al*al>0 and min(t,qq,j,A,tau)>0
        if name=='G287':
            psi=v[32]
            assert 2*psi-q('1.703')*U*psi*psi>0
        K=1+c-q(C)/(4*q(om)*A)-o
        keep(name,i,9 if i==1 else 10,K,c*qq/(4*(z+be)))
assert len(out)==20
assert min(v[-1] for v in out)>F(462414,10**6)
for name,row,k,loss_up,reserve_down,_ in out:
    print(name,row,k,loss_up,reserve_down)
```

All twenty controls passed. The older dual certificates need no numerical rerun for this repair: (5) shows their previously certified residual is a weaker consequence of the corrected analytic inequality. The existing exact-arithmetic and parser repairs remain required independently.

## 6. Remaining obligations

The two missing terms must be written into V238/V239 and every affected consumer or supplied as one explicit general repair lemma, with the K-versus-K+χ distinction retained. The source's claim that the uncorrected trace is exact must be removed. Until that editorial repair is integrated, the uncorrected archive contains a false statement even though the repaired conclusions are valid under the original hypotheses.

No unresolved coefficient or analytic sign remains **for this correction at k=9,10**. The proof of `𝓡≥σC`, the numerical-range floors, the prior moment/exterior inputs and the original residual sign certificates remain the named shared assumptions already audited elsewhere. This report does not certify the other ties or settle the separate missing-source concerns raised in the external review.
