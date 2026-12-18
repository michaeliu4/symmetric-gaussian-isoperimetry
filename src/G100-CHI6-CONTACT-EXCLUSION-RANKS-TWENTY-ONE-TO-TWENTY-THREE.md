# G100. Rank-six contact exclusions in ranks twenty-one through twenty-three

This continues [G099](G099-CHI6-CONTACT-EXCLUSION-RANKS-TWENTY-FOUR-TO-TWENTY-NINE.md) in the same [G097 aperture](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md). The coordinator independently ran all 16 exact rows from the [checker](G100-chi6-ranks-21-23-replay.py), with identical [output](G100-chi6-ranks-21-23-replay.out). This interval alone does not determine the next rank transition.

## G95. Sixth branch: continuing the same gauge through 21–23

Use G94, **without any change in the transfer**, on the following ranks and pressure subdivisions:
    
    n   successive pressure boundaries                 upper radius
    21  .3525  .37 .38 .39 .40 .42 .4265              26.3
    22  .3507  .37 .38 .39 .40 .4171                  27
    23  .3489  .37 .38 .39 .40 .4083                  27.7

All lower supports and C caps use R112–113 in exactly the G94 manner; the S71 coefficient w is zero in every row. One angular vector per rank suffices. All G94 elementary bounds remain valid. The same arithmetic check over the sixteen rows (geometry-G95.py, .out) gives spectral coefficients \(>1.85\cdot10^{-6}\), C feasibility margins \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular coefficients \(>10^{-5}\), depth at most eight. This excludes effective ranks 21–23 in the stated contact and nonround lower-knot scope.
