# G096. Rank-five contact exclusions in ranks ten through twelve

Geometry G92. Scope: the [G091 aperture](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md) using the exact right endpoint of [S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md). See [G095](G095-CHI5-CONTACT-EXCLUSION-RANKS-THIRTEEN-FOURTEEN.md) for the angular gauge used here. Author and coordinator exact runs agree on every numeric line of the [28-row replay](G096-chi5-ranks-10-12-replay.py) and [output](G096-chi5-ranks-10-12-replay.out). The coordinator also independently replayed all previous G093/G094 numerical rows (44 total) with identical outputs. No new all-rank conclusion follows until ranks six through nine are resolved.

## G92. Extension of G91 through effective rank ten

Within G87's contact selection, including nonround lower-knot winners in the same pressure aperture, **ranks 10,11,12 are impossible**. With G88–91 this leaves 6–9. This uses the same finite auxiliary polynomial inequality method and has no conclusion for a winner outside the given contact hypotheses.

Apply G91 literally with R103 upper radii \(15.6,16.5,17.4\) respectively and R104 lower supports at \(b_1\), and R105b \(C_*\) at \(b_0\). Use \(e=.25,\theta=1.5,\ U_c=3,3.2,3.3\) respectively (other spectral data as in G90). Use successive pairs in the following closed partitions:

    rank 10    .4157 .42 .43 .44 .45 .46 .47 .48 .49 .502
    rank 11    .4104 .42 .43 .44 .45 .46 .47 .48 .49 .502
    rank 12    .4057 .41 .42 .43 .44 .45 .46 .47 .48 .49 .502

As in G91 the exact data are in ROWS (geometry-G92.py); here each rank shares its angular gauge across the entire pressure range. The 54 scaled quantities now have moduli \(\le1.5\), and the G91 absolute bounds on the angular fields and L, T error derivatives still hold by direct substitution. The rational certificate (geometry-G92.out) has 28 positive spectral checks with minimum \(>1.91\cdot10^{-6}\) and C feasibility margin \(>9\cdot10^{-9}\), and 28 positive pressure-cell checks with \(B_i(Jv)>.000019 B_i(J)\), normalized angular coefficients \(>1.0019\cdot10^{-5}\) to depth at most six. These are rerunnable scalar checks, not yet a conceptual substitute for them.
