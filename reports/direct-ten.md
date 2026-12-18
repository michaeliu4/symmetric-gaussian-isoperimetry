# Direct nine/ten contact comparison (18 December revision)

The active proof is §12 of [gaussian.tex](../gaussian.tex), for both a strict deficit and an equal-mass intermediate-pressure contact. It uses the fixed-knot R143 certificate with its shifted angular mean. The older B237/S114 prescribed-ten value bridge is not a dependency. [ten.md](ten.md) records that historical bridge and the still-used R143 analytic and pointwise material; its auxiliary value claims are not imported.

At the contact write w=τ9, p=J(w), δ=v−w≥0, h=p/(1−w), P=p−hδ. The fixed reference radius is R=F10⁻¹(w), not F10⁻¹(v). The support and matrix arguments in S098T/B067 extend using P/v<.9791 and P/(1−v)>1.2701; no lower bound P/v>.978 is required. The centered degree-two projection is unchanged because a scalar mass correction pairs to zero against traceless harmonics.

For angular probability E0 and W=F10(r)−w, E0W=δ. Square completion supplies the new mean correction 2δ E0φ−δ². The unchanged pointwise R143 certificate therefore implies

    0 ≤ P E[min Q/L] ≤ (−h+d_b+2θ sup φ)δ−θδ².

Here d_b<.341, θ<.66 and sup φ<.6. For δ>0 the right side is less than −.1371δ−θδ². For δ=0 the strict off-diagonal remainder forces r=u=R, contradicting the strict contact pressure bracket. This excludes contacts; it does not separately assert the old prescribed-ten value theorem.

`../direct-ten.py` independently reads the archived integer R143 arrays and checks the new bounds with rational degree-nine Bernstein coefficients on 36 cells and both radius endpoints. `../release/checks/low/tie.py` supplies rational knot brackets. The original 19,608 pointwise checks and analytic error transfer remain necessary: see [the verifier index](../VERIFIER-INDEX.md) for the exact commands and `release/checks/low/knot_ten.py` for the independent pointwise implementation. Neither short script alone verifies the geometric reduction.
