# The 16/17 crossing in dimensions 28 through 48

Both the equality and strict-deficit cases use ordinary and product stability and the common exterior hazard. The proof in §14 puts four bounds on the same contact. The first comparison uses the dimension to give an upper bound for the normalized reciprocal support. The exterior calculation gives a lower bound. The two inequalities become incompatible after 35 simultaneous updates. No convergence hypothesis or untested interpolation between sample points is involved.

Run [gap.py](../gap.py) and [iterate.py](../iterate.py) from the repository root. The first verifies the pressure extension of the odd gap. The second gives the [full sequence](../replay.txt) and the final bounds. Here D ≤ 0.114921, gamma ≤ 0.581525, kappa ≤ 0.287736 and lambda ≤ 0.308230. The dimension then forces y < 0.79184 while the exterior comparison requires y > 0.81195.

## Analytic inputs

The two new programs are at the repository root. Paths refer to this repository.

- Use the common hypotheses of §§7–8 and §10.1. The pressure bounds use src/B158-CYLINDER-TIE-BRACKETS.md, release/checks/windows.py and §11.
- The corrected chain in src/ is S98zzo.md, S98zzp.md with R184a.md, S98zzq.md, S98zzr.md, R184.md, S98zzt.md, R265.md, R266.md, R271.md (angular estimate) and R192.md. R192 uses RANK-R156-RECIPROCAL-CONCAVITY-AND-EXTERIOR-REVERSE.md and R270.md (exterior derivative). In this application L in R192 equals λD. The limit d ≤ 47 comes from the range of Proposition 14.1. This route does not require R185, R193 or R195 as stronger entry estimates.
- For the odd gap use src/G293.md, the two-square estimates of src/R262-odd-gap.md, src/T266.md and replays/quarter/T266a.md, and the dimension-68 row of src/T268.md, with the pressure endpoints rechecked in the top-level gap.py. For the two shell estimates see src/T213.md, T223.md and T225.md.
- For regression use src/R255-opposite-gram.md, (255.1), and R251-contraction.md, §3. The covariance estimate uses src/R270-covariance.md and replays/quarter/V271.md. In the scalar endpoint shortcut take h ≥ 4s, as h=5s here. Keep the D factor in the monotonicity test in §14.4. For the joint odd and even cost use src/G306.md and V276.md, (276.3) at zero shift. The narrower numerical corollary is unnecessary.

## Interpretation

The regression argument replaces the older R294 calculation. Historical field, partition and affine checks are retained for comparison. The 21 cases use the two programs above and the indicated analytical arguments. In particular the old binary64 assumptions for R294 are unnecessary here. The rank-16 cases in dimensions 17 through 27 have a separate proof and still use the indicated finite checks.
