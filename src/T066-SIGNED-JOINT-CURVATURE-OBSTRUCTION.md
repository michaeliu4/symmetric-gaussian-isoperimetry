# T66. A signed, joint high-curvature obstruction without pointwise principal or norm caps

Suppose K is smooth compact convex centrally symmetric, stationary H=u−b with 0<b≤.0001 and stable for centered even tests, and use T63 notation including normalized surface expectation E, s=|A|, q=s², a=tr A³/s³, z=tr A⁴/s⁴, m=Es, R=E(1+q)(s−m)², B=b/U. H,s>0 by the T64 regularity observation. Write Z=E[min(1,s³) z]. The following is necessary if P+b(γ(K)−1/2)≤1/√π:
    
    W_c := E (q−1) Σ_i κ_i(κ_i−c)₊ > .00001 [R+m²B+Z]            (66.1)
    for EVERY c∈[.008m,.01m].

In particular W_c is signed, not its absolute value or positive part. The geometric meaning is that excess in norm must be positively coupled to the *same points'* large principal directions across a band of thresholds. No lower bound on s, upper bound on s or κ_max, or product stability is assumed. This strengthens the V39 exclusion at somewhat smaller pressure. It does not yet rule out such joint high tails.

**Proof.** Suppose (66.1) fails at some allowed c. Set k=1.94, r=.262, F=max(s,.1m), h=F−s, t=s−m, v=s−1, δ=1−m, w=u/U−1, L=1−Eq−B and K₀=|∇A|²−|∇s|². As in T63,
    
    L=E(s+m)tw,    2Ew²≤L≤R,    B+Et²+L=1−m²,
    E K₀+2E(t−mw)²+m²B≤b E a s³.                            (66.2)
    
Keep the signed term in the spectral threshold proof of V39, applying the convex spectral potential Σ(κ_i−c)₊²/2 and the singleton Codazzi inequality on s>.1m, where κ_i≤c implies κ_i/s≤.1. Precisely, integrating DΦ with DA=(1−q)A−bA² bounds EΣ_{κ_i>c}|∇κ_i|² by W_c+b EΣ_i κ_i²(κ_i−c)₊. Smooth convex approximation and the diagonal Hessian bound justify this even at multiple eigenvalues, as in V39. Together with centered stability this gives

    E K₀ ≥ k R_F−2W_c−2b E Σ_i κ_i²(κ_i−c)₊,    
    R_F=E(1+q)(F−EF)².                                      (66.3)

We first bootstrap m. Expansion of the centered square gives
    
    R_F≥R−2[1.01m+E q t]E h,    E q t=E(s+m)t²≤1.25R.
    
We have E h≤.1m and E h≤.1R/(.81m) from s≤.1m on the tail. Hence R_F≥[1−.202/.81−.25m]R≥.5R. Using (66.2)–(66.3), Z≤E s³, E s³≤m³+2.25R, and failure of (66.1), obtain
    
    .97 R+m²B ≤3b E s³ +2W_c ≤.00032m³+.00074R+.00002 m²B.
    
Thus R<.000331, B+2R≤.00064m/.96926<.000661 and m>.9996. In particular R_F≥R−2.022 E(.1−s)₊. Now c>.007996, so 2(κ−c)₊≤63κ². Split at s=1.1. On s≤1.1, Σ κ_i⁴=s⁴ z≤1.47 min(1,s³) z. On s≥1.1, Σ κ_i²(κ_i−c)₊≤s³≤61(1+q)t², since s³/[(1+s²)(s−1)²] decreases to the right of 1. Therefore, abbreviating R_+=E[1_{s>1}(1+q)t²],
    
    2r b E Σ κ_i²(κ_i−c)₊ ≤ .00243 Z+.0032 R_+.               (66.4)
    
**Scalar input, with reserve.** Use the paired normal average Y from T63. Let C(s)=.375+.075 min(1,s³). Then
    
    Y−1≤(1−q)/4+C(s)v²−r b a s³−.003 min(1,s³) z
                         +.0001·1_{s>1}(1+q)v² .                (66.5)
    
On s≤1 this is V39. On s>1 use V35: after moving r b a s³+.003z to the left, the contact saving and adverse slope are
    
    M=.064z+.22b²−.237ab,    N=.049z+.14b²+.886ab.
    
One has M≥.0001(z+b²) by a²≤z and 4·.0639·.2199>.237². If z≤.001 then N≤(.049√.001+1.026·.0001)√(z+b²). If z≥.001 then M≥.063z and N≤.052z by b/√z≤.0001/√.001. In both cases N²/(4M)<.045, so V35's .155v² increases to at most .20v², and the remaining r b a(3+v)v²≤.0001(1+q)v². This proves (66.5).

**Integration.** C is nondecreasing, so E C(s)v²≤E C(s)t²+.45δ². Using (66.2)–(66.5), add .40[L−2Ew²]≥0 and complete the square in w as in T63. This gives
    
    EY−1≤(.25−rm²)B+.45δ²+E g(s,m)t²+1.028 E(.1−s)₊
          +2rW_c−.00057 Z+.0033 R_+,
    g=C(s)−2r−rk(1+s²)+[4rm+.65(s+m)]²/[8(rm²+.40)].
    
Here .45δ²≤.000091(B+2R), and by the assumed failure 2rW_c≤.00000524(R+m²B+Z). Thus the total extra cost in R is at most .00019R+.0033R_+. For s≥1, g+.01(1+s²) is strictly negative: its derivative is bounded above by −2(rk−.01)s+.65[4r+.65(s+1)]/1.6<0 there and g(1,m)≤g(1,1)<−.0495. For s≤1 the cubic estimate of V39 applies: g≤g(s,1)≤−.00054 using g''(s,1)≤−.407, g(.55,1)<−.000769, |g'(.55,1)|<.01352. For 0≤s≤.1 use the tangent at 0 to obtain g+.00019(1+s²)≤−.1124+.417s. Then
    (.1124−.417s)(.9992−2s) ≥ .1123−.642s > 1.028(.1−s).
Since t²≥.9992−2s here, this pays the clipping term. The remaining coefficient .25−rm²+.000091+.00000524 is negative and B>0. Therefore EY<1, contrary to the nearest-foot lower bound [1/√π−b(γ(K)−1/2)]/P≤EY. This proves (66.1).


Internal verification is scoped to the stated hypotheses, not a proof of the full Gaussian profile independent of the projective input.
