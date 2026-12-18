# B175. A dimension-51 witness after spending only the shifted-cubic price

**Claim.** On the same independent Gaussian route, any strict counterexample to Barthe's prescribed-dimensional **perimeter value** inequality already occurs in ambient dimension 51. This improves [B174](B174-DIMENSION-52-WITNESS.md) by one. It is not a proof of the profile in dimension 51; the pressure cutoff .22 and unrestricted equality status do not change.

Suppose \(n=52\) is the essential dimension of a positive T133 contact (B174 has already excluded larger n). R186 excludes \(b>.25\) when \(n\ge51\); B151 excludes \(b\le.22\). Thus only the same five quarter-pressure chords can occur. Retain the complete argument of B174, including its corrected trace, true y-dependent pressure, no-commutation tangent cubic, and the .18 odd gap. Make only the following changes.

## 1. Keep the centered angular term

Use \(.80p_0 H(r)\) in place of \(p_0 H(r)\) in both copies of \(Z(r)\) in the B174 lower paired square and its upper paired square. This is the centered angular estimate of [S98zzd §3](S98zzd-RANK-69-REGRESSION.md): it holds provided \(\chi(\chi-c')^2\le .80\) for both weighted centers \(c' = Eq\chi/Q,\ E(s\chi)/m\), where \(\chi=\operatorname{tr}(A/s)^3,\ 0\le\chi\le1\). Both centers exceed .112. Indeed \(a\ge\sqrt{(1-B)/(n-1)}>.1317\), since \(n\le55,\ B\le.0625\). By the old quarter estimates \(Q>.9339,\ \operatorname{Var}(s)/b^2\le.527,\ b<.246\), so \(m>.949\). As in S98zzd, \(H_{\rm mean}\chi\ge s\) and Cauchy give \(c'\ge a m^3/[(1-B)Q]\) and \(c'\ge a m/(1-B)\) respectively. Their lower bounds are at least \(.1317(.949)^3>.112\), and \(\max\{(1-.112)^2,4/27\}<.80\). The upper \(j/T\) ceilings for the independent centered-tensor variance test stay unchanged. In the pair comparisons check the two signs on the coefficient of \(L/T\) with the new factor .80, not the old signs with factor 1 alone.

## 2. A sharper joint cubic on the 21/22 chord

For that chord only, apply [S98zzw](S98zzw.md) with \(p=.221\) and \(H=\max(.4,c\,a_++ .028)\) at the current trace iteration. It supplies another upper coefficient for the **cubic penalty**
\[
V_{\rm cub}=\frac{V[(1-pH)^{-1}-\ell_-]}{1-.023pV},\qquad
 V=\frac{1+1/.18}{(1-B_+)^2(1+.471(.22)^2)^2}.
\]
Use \(\min(V_{\rm eff},V_{\rm cub})\) in the cubic only. This is not an upper bound for the separate matrix regression. Indeed S98zzw integrates a resolvent derivative between the shape and tangent regressions and spends the two nonnegative remainders of the **same shifted cubic**. It is legitimate to take the minimum because \(2cy-g>0\) and each term independently bounds that cubic. The companion checks \(.48\le g\le .50,\ c a_+\le .497,\ H\le .525,\ V<6.79\) at each pass. The actual lower requirement \(ca\ge gb/2\) follows from \(a\ge b/2,\ c\ge2.65,\ g\le.50\). There is no second charge of those remainders in the final signed comparison.

The fixed shift and pair parameters \((c,t_0,t)\) are \((2.65,.43,.40)\) on 21/22, and \((2.80,.40,.39)\) on the other four chords. Change the dimension threshold N to 52, and retain the same 48 ratio intervals, the same directed six-pass feedback and the same slope endpoint checks. The five exact minima exceed \(.0021565,.0017930,.0099705,.0113585,.0193196\) respectively. The checks do not use R185, R267, any mixed-field derivative conclusion, or any enumeration of Gaussian competitors.

This excludes essential dimension 52 and proves the stated value witness by Gaussian free-line padding. A further dimension reduction, an exclusion of the whole quarter band, and equality in the missing dimensions are separate tasks.

Independent Reflections rational replay reproduced all five margins and checked the centered angular bounds, the S98zzw cubic-payment scope, and substitution into the paired squares. S98zzw itself was cold-read independently by Reflections and Rank. No external refereeing or novelty priority is claimed.
