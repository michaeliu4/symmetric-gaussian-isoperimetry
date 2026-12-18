# V238 trace correction and every k14 consumer

17 December 2026. Independent end check against the pinned sources at `base-edition`. This report alone is edited. No numerical experiment or certificate rerun was performed for this check.

**Verdict.** The trace identity printed after V238 (238.1), and repeated at the end of V239 §4, is false. The first review identified the correct missing term and the correct direction of its effect. Retaining the unused favorable term in V238 §1 repairs the active k14 consumers **V239, T234 and G277**, with large uniform rational margins. The same repair also applies to the optional k14 refinements G278/G279, including both pressure branches of G279. No existing scalar coefficient, field, parameter choice, partition or sign threshold needs to change. The repair is not a universal assertion for arbitrary dual parameters: the coefficient condition and its verification for these consumers are given below.

The affected active exclusions are k14/effective n18 (both G277 and T234) and n19 (V239). The n15–17 B235 moving-frame route does not use this trace conversion. The other active k14 exclusions likewise do not use it. This addresses one specific analytic defect; all unrelated hypotheses and previously recorded verification limits remain as before.

## 1. Direct noncommuting trace calculation

Use the V231/T229 conventions

\[
F=F^{\mathsf T}>0,\quad \Sigma=\Sigma^{\mathsf T}>0,\quad
N=N^{\mathsf T},\quad C=N-F\Sigma^{-1}F\succeq0,
\]
\[
M=F\Sigma^{-1},\quad\Delta=N-aF=\Delta^{\mathsf T},\quad
\operatorname{tr}\Delta=0,\quad m_0=\operatorname{tr}C,
\quad m_1=\operatorname{tr}(CM),\quad
\Gamma/b=\operatorname{tr}(\Delta F^{-1}\Delta).
\]

The letter M here is the position predictor, not the mean curvature matrix. Define

\[
Q_C=\operatorname{tr}(CF^{-1}C)
    =\|F^{-1/2}C\|_{\mathrm F}^{,2}\ge0.
\tag{1}
\]

Because C,F⁻¹,Δ are symmetric, trace reversal gives
\(\operatorname{tr}(CF^{-1}\Delta)=\operatorname{tr}(\Delta F^{-1}C)\).
Now use \(\Delta=(M-aI)F+C\) on the latter expression:

\[
\operatorname{tr}(CF^{-1}\Delta)
=\operatorname{tr}((M-aI)C)+Q_C
=m_1-a m_0+Q_C.
\tag{2}
\]

Moreover, \(N-C=F\Sigma^{-1}F\), so

\[
\begin{aligned}
\operatorname{tr}(M\Delta)
&=\operatorname{tr}((N-C)F^{-1}\Delta)\\
&=\operatorname{tr}((\Delta+aF)F^{-1}\Delta)
       -\operatorname{tr}(CF^{-1}\Delta)\\
&=\Gamma/b+a m_0-m_1-Q_C.
\end{aligned}
\tag{3}
\]

The middle equality uses \(\operatorname{tr}\Delta=0\). This derivation does not move a variable coefficient across a trace, assume that M is symmetric, or assume that F,N,Σ commute. Equation (3) also follows directly from the **correct** V231 (231.2), which leaves \(\operatorname{tr}(CF^{-1}\Delta)\) unexpanded. V231 is not itself the source of the error.

Thus replace the sentence at `src/V238.md:36` and the trace identity at `src/V239.md:162` by (3).

## 2. Both signs of the omitted term

### The adverse occurrence in the support square

The unexpanded (238.1) at `src/V238.md:33` is correct. Substituting (3) gives

\[
\begin{aligned}
\mathbb E H_rF_r={}&
2a m_0-r(\Gamma/b+a m_0-m_1)
+(r/a+2a/(r+B))\xi-(2S-rh)/a
\; +rQ_C .
\end{aligned}
\tag{4}
\]

In V239 the parameter r in this formula is called j. The shifted support square contains \(2\zeta\mathbb E H_jF_j\), multiplied in the final upper comparison by k. Consequently the corrected **upper** side has the additional term \(+2k\zeta j Q_C\). When the lower-minus-upper residual is formed, its contribution is

\[
-2k\zeta j Q_C.
\tag{5}
\]

This term is adverse when the displayed k,ζ,j are positive. Simply deleting it because \(Q_C\ge0\) would be invalid.

### The favorable occurrence in the angular cross term

Put \(J=NF^{-1}\), \(\mathcal R=\mathbb E A^2-N+bNF^{-1}N\), and \(R=\operatorname{tr}\mathcal R\). The separately proved numerical-range and odd-regression inequalities are

\[
\operatorname{Sym}(J-gbI)\succeq0,\qquad
\mathcal R\succeq\sigma C.
\]

Since \(\mathcal R-\sigma C\) is symmetric positive semidefinite, the trace of its product with J−gbI equals the trace of its product with the symmetric part of J−gbI and is nonnegative. Therefore

\[
\begin{aligned}
\operatorname{tr}((J-aI)\mathcal R)
&=\operatorname{tr}((J-gbI)\mathcal R)-(a-gb)R\\
&\ge\sigma\operatorname{tr}((J-gbI)C)-(a-gb)R\\
&=\sigma(m_1-gb m_0+Q_C)-(a-gb)R,
\end{aligned}
\tag{6}
\]

where \(J=M+CF^{-1}\). This is exactly the fuller inequality already printed at `src/V238.md:13–15`, before its favorable \(Q_C\) term was discarded. The angular expansion has coefficient 2/b on this cross. Its lower comparison must therefore retain

\[
\frac{2\sigma}{b}(m_1-gb m_0+Q_C).
\tag{7}
\]

After multiplying the angular lower comparison by K, (7) supplies \(+2\sigma KQ_C/b\). Combining it with (5), the correct final residual is

\[
\boxed{\quad \mathcal E_{\rm printed}
 +\left(\frac{2\sigma K}{b}-2k\zeta j\right)Q_C.\quad}
\tag{8}
\]

Here \(\mathcal E_{\rm printed}\) is the expression whose scalar coefficients were already checked in V239 and its consumers. Its old coefficients are unchanged after the remaining nonnegative term in (8) is discarded. The multiplier of the favorable cross is **K**, not K+χ: V239 uses K+χ only on the separate moment T₀. This distinction is explicitly recorded at `src/V239.md:146` and is preserved in (8).

## 3. No duplicate residual or covariance payment

The angular expansion before taking any bounds is

\[
bT=
\operatorname{tr}(J-aI)(F-bN)(J-aI)^{\mathsf T}
+2\operatorname{tr}(J-aI)\mathcal R
+\mathbb E\operatorname{tr}(A-J)A(A-J)^{\mathsf T}.
\tag{9}
\]

Equation (7) refines the **middle cross term**. T231's normal-column recovery bounds the **last residual square** and replaces its old trace-square lower bound; it does not spend the middle cross. Hence retaining (7) is compatible with the single T231 normal-column recovery in V239/T234/G277. One must still not add the old \(yR^2/(1-B)\) recovery to T231's replacement.

The joint shifted square in V239 §3 also remains unchanged. The correction (4) modifies its linear cross with \(F_j\); it does not change the field \(F_j\), the bound \(\operatorname{Var}F_j\le3.161D\), or the bound on the normal quadratic \(\varphi\). In particular

\[
b^2\operatorname{tr}(\Delta F^{-1}NF^{-1}\Delta)
=\Gamma-b^2T_0
\]

is an exact consequence of \(F-bN=\mathbb E A\) and the definition of T₀. It contains no use of the false trace conversion. The shared correction square still cancels both signed covariances exactly; its cross-variance Young bound is paid once. No additional copy of \(\operatorname{Var}F_j\), \(\operatorname{Var}\varphi\), or support variance is being introduced by (8).

V232's independent pressure-law identity contains another positive \(Q_C\) term in \(\Gamma/b\). The old V239 proof used a **weakened** V232 inequality with that term discarded. Keep that weakening: (8) does not need or count the V232 term. If one retained it when subtracting γ times the V232 slack, it would contribute the additional favorable \(+\gamma Q_C/b\), but no such extra reserve is used here. This separates the two simultaneous inequalities from any assertion of two independent residual budgets.

If \(Q_C=0\), then C=0 because F>0, and all these corrections vanish. There is no division by \(Q_C\), \(m_0\), or a defect that might vanish.

## 4. A uniform coefficient bound, including the extra trace price

The active consumers use

\[
B=ab,\quad
C_0=2z(1+t)+2\alpha+2t\beta+\alpha^2,
\]
\[
k=\frac{c/(2B)+u_{\rm tr}-A\tau^2}{C_0}>0,
\qquad
\zeta=\frac{\sigma t q_0}{j/a+2a/(j+B)}.
\tag{10}
\]

Here q₀ is the second odd-witness multiplier (G277 calls it \(q_0'\)), not the geometric quantity 1−B. The column-completion parameter j is positive even when the unrelated parameter ρ is negative. Also t,q₀,A,a,b are positive.

Every row audited below has z>1/2. Thus

\[
C_0=2t(z+\beta)+(\alpha+1)^2+2z-1>2t(z+\beta)>0.
\]

Since \(j/a+2a/(j+B)>j/a\) and \(A\tau^2\ge0\), (10) gives the exact uniform estimate

\[
\boxed{\quad
\frac{b}{\sigma}k\zeta j
<\frac{q_0(c+2Bu_{\rm tr})}{4(z+\beta)}.
\quad}
\tag{11}
\]

Consequently the normalized coefficient in (8) satisfies

\[
\frac b{2\sigma}\left(\frac{2\sigma K}b-2k\zeta j\right)
>K-\frac{q_0(c+2Bu_{\rm tr})}{4(z+\beta)}.
\tag{12}
\]

Unlike an approximate relative-error estimate, (11) includes the extra trace price exactly. If

\[
u_{\rm tr}=\frac{\eta_{\rm tr}}{20Aa^2b^2},\qquad
2Bu_{\rm tr}=\frac{\eta_{\rm tr}}{10Aab},
\tag{13}
\]

then on the active T234/G277 rectangles, \(\eta_{\rm tr}=.00002\), A>.25, a>.24 and b>.268, so

\[
2Bu_{\rm tr}<\frac{1}{500000(.25)(.24)(.268)}
=\frac1{8040}<.00013.
\tag{14}
\]

V239 has \(u_{\rm tr}=0\). G279's lower-pressure refinement has \(\eta_{\rm tr}=.00004\), A>.24 and the same a,b lower bounds, giving

\[
2Bu_{\rm tr}<\frac{.00004}{10(.24)(.24)(.268)}<.00026.
\tag{15}
\]

All decimal inequalities below are rational inequalities on enclosing boxes; no numerical sampling or machine-rounding premise is used.

### V239 and T234: all four rows

The displayed values of \(r_0=C_{\rm ang}/(20A)\) are <1/2 in all four rows. Thus V239 has K>2.15 and K>2.46 in rows I and II; T234 has K>2.01085 and K>2.08641. Uniformly use

\[
K>2.01,\quad q_0<1.52,\quad c\le1.96,
\quad z+\beta\ge6.2,\quad 2Bu_{\rm tr}<.00013.
\]

Hence

\[
\frac{q_0(c+2Bu_{\rm tr})}{4(z+\beta)}
<\frac{1.52(1.96013)}{24.8}<.121,
\]

and the normalized coefficient (12) is >1.889, in particular **>1.88**. This proves positivity throughout each complete a,b rectangle, including its boundary and the overlap at a=.244 in V239 and a=.248 in T234. The R226 trace term in T234 is already included through (14); it is not absorbed informally into a negligible relative error. The signed .35 covariance shift changes J₀ but not (10)–(14).

### G277: the other half of the n18 exclusion

This active consumer must not be omitted. It uses the V239 dual on \(.2437<a<.24531\) to contradict the D≤.0888 branch. Its modified angular coefficient is

\[
K=1+.4849-\frac{2.592}{20(.25835)}-.35
  +d_g(2\psi_0-1.703b\psi_0^2),\quad \psi_0=.42.
\]

Here \(d_g>0\) and \(2-1.703b\psi_0>0\) for b<.272. Also \(2.592/5.167<.502\). Thus K>.6329. The remaining parameters give \(q_0=.8706<.9\), c=.4849<.5, z+β=5.2855>5, and (14). Therefore the subtracted quantity in (12) is <.9(.50013)/20<.023, leaving normalized reserve **>.60**.

G277's additional exterior term and its two endpoint tests \(\Phi\), \(\Phi+.373DL_2\) do not alter this calculation: the corrected nonpositive expression is the same printed expression plus the nonnegative term in (8). The physical-start condition Ψ>0 was imposed before this dual; the Ψ≤0 branch uses a separate exterior argument without V238 §2.

### Optional G278 and both G279 pressure branches

These are k14/d16 (effective n17) refinements, although the active B235 proof instead uses V241/V242/S99r.

G278 has

\[
K>1+.4088-.508-.484=.4168,
\]

since \(2.591/[20(.25525)]<.508\) and its d_g term is positive. This covers the unmodified G278 box and G279's upper-pressure box using the same parameters, with the larger a endpoint .249448 and b≥.2689. G279's lower-pressure comparison has

\[
K>1+.38647-.505-.47141=.41006,
\]

because \(2.514/[20(.249424)]<.505\) and its d_g term is again positive. For all these rows,

\[
K>.410,\qquad q_0<.411,\qquad c<.41,
\qquad z+\beta>4.27,
\]

and the conservative doubled-trace bound (15) applies. The subtracted term in (12) is <.411(.41026)/17.08<.010. Thus the normalized coefficient is **>.400** throughout all these rectangles. The extra \(\eta_{\rm tr}=.00004\) in G279 is explicitly covered. The branches meet at b=.2689, and both include that endpoint; no pressure-selector gap appears.

## 5. Scope, branch selectors and unaffected k14 uses

The argument keeps two **global moment inequalities for the same body**. Its coefficients may depend on the body's a,b and on the preselected parameter row, but no pointwise selector on the hypersurface has been introduced. Equation (12) is uniform on every selected row, so it holds whichever admissible row is used at an overlap. Signed scalar endpoint choices within the already checked affine certificate are unchanged. In particular:

- V239 uses D>.110; G276 supplies the opposite D≤.110 contradiction. Only V239 uses the false trace conversion; G276 uses V231–233/T229 without the second V238 projection.
- T234 uses D>.0888; G277 supplies the D≤.0888 contradiction. **Both** require the correction. The endpoint .0888 belongs to G277's branch. T234's signs \(-H_1,-V_1-BH_1\) and G277's identical combination still use h≥Bv, unchanged.
- G278 and G279 are affected ancillary results. They are repaired above but are not premises of B235's bottom-three-dimensional frame. Their inherited geometric/analytic inputs have not been re-audited here.
- T230, T232, V235, V236, R223, R224 and G265/G268–G276 use no conversion of \(\operatorname{tr}(F\Sigma^{-1}\Delta)\) to \(\Gamma/b+am_0-m_1\). T232's normal-column shift is T231, not V238's extra even quadratic. V232's explicit \(Q_C\) is correct and was discarded favorably. Their active k14 n20–25 conclusions are unaffected by this error. The physical-cubic high bands n26–48 likewise use none of the offending conversion.
- V241/V242/S99r, the active n15–17 route, use a different reciprocal moving frame and centering calculation, not this pressure-law trace. No numerical constants or exactness repairs in that route are altered.
- V240 uses the distinct residual \(\nu-NF^{-1}Y\) and the correct identity \(b\operatorname{tr}(NF^{-1}\Delta)=\Gamma\). Its reference to a V239-shifted support square is a warning to retain cross terms, not a claim based on the false equality. V256 cites V238's skew-rotation identity only; that identity is not the false trace conversion. V253's moment-law use of T₀ is likewise separate. No correction to those structural statements follows merely from this defect.

This inventory was obtained by reading the active k14 chain and searching the source packet for V238/V239 and their trace occurrences. Transfers to other ties (R229/R230/R232/R233/R236/S99u/S99w and related notes) require their own parameter bounds; this report does not infer them solely from the k14 margins.

## 6. Minimal repair to carry into the publication proof

1. Replace the false expanded trace by (3), while preserving the correct unexpanded (238.1).
2. Strengthen the V238 §1 lower comparison to retain (7).
3. In V239 and every affected consumer, append the net term in (8) to the final nonpositive residual and invoke (11)–(15) with the appropriate row bounds above.
4. Discard that net nonnegative term, then use the already proved scalar signs exactly as before. Keep only K copies of the cross gain, not K+χ, and keep T231's replacement of the old residual trace-square.

This is a proof repair, not merely a report that a numerical dual still passes. It establishes the necessary sign for every admissible state in each stated k14 rectangle, includes the extra trace input, handles C=0, and leaves the scalar certificates and boundary joins intact. **No blocker from the V238 trace defect remains for the active k14 exclusions.** The full Gaussian theorem's other prerequisites and pending work are outside this verdict.
