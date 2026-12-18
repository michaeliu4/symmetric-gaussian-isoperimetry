# SA01. Resolve the pressure-series file collisions without overwriting either proof

Audited work directory: src/
Source commit for **every** original below (H20): `H20`.
Comparison tip: `later comparison`.

All 2,218 blobs in the H20 work directory were compared to the 3,221 entries at the comparison tip by basename and SHA. Thirty identical paths changed; R229.md and R230.md already have exact equal-SHA sidecars R229-high-pressure.md and R230-high-pressure.md. The following 28 old blobs were absent at that tip under any name in the directory. All 28 original contents were also fetched at source and their Git blob SHAs matched. These are basename collisions with the later, unrelated Rank series, not counterexamples or mathematical corrections. These 28 originals are restored under the sidecar names below, keeping current Rank files intact. Use each sidecar in place of its old name only when following the earlier Reflections/pressure chain; for an old replay use an isolated checkout of the original H20 commit, or copy the sidecars back to original names in a separate replay directory. The [version map](PROOF-ARTIFACT-VERSION-MAP.md) records the histories. Companion output names in .txt retained at tip still refer to Reflections, not Rank's newer .out. Later Rank citations use the unqualified names unless the cited content explicitly concerns a high-pressure region.

| Original at H20 | Exact Git blob SHA (H20) | New unique alias | Earlier consumers / intended use |
|---|---|---|---|
| R202.out | dc8227d8e55ac7bc16d527dab2eb06ecd1cc2a00 | R202-h20.out | Optional sign replay for R202-REAL-RADIAL-BARRIERS-038-TO-050.md (R202.py remains original); used by R206 §§2–3 → B115 §2. |
| R204.md | 07d7cb66612b8378983161ead3d7d11d53c6d656 | R204-h20.md | R206 §2 Schur interpolation; R216 §1 inverse support, G187 §§1–2 → B115 §2/B128 §1. |
| R204.py | af072daedf4b4d96c0c0f5d45a15c29364f41b3f | R204-h20.py | R206 §2 Schur interpolation; R216 §1 inverse support, G187 §§1–2 → B115 §2/B128 §1. |
| R206.md | f7a642eceb08844d0a911c206488eb5f47878acf | R206-h20.md | B115 §2 all s at .38<x≤.50, short-radius reserve also uses V128. Preserve R206.tail.py + .tail.txt. |
| R206.py | 1515a5e1e666cba2c11f15a326260a0199900881 | R206-h20.py | B115 §2 all s at .38<x≤.50, short-radius reserve also uses V128. Preserve R206.tail.py + .tail.txt. |
| R210.py | 35b2c79a0eeb69ea7e869a11ca075eaad49a4e25 | R210-h20.py | B128 §1 and G180a fixed shoulder s≥4; R230/230a-high-pressure and R248 quarter clipping. |
| R212.py | 655b47948cec7962796b7662af62685acb52c673 | R212-h20.py | B128 §1 and G180a fixed shoulder 2.5≤s≤4; R217 §1, R231-high-pressure, R250 and R255 §1. |
| R213.py | 890fcc20c6b2a3de257f1d278c99ebd175519c8f | R213-h20.py | R214 Reduction → R214a via B128 §1; R215 and R229-high-pressure radial nodes. |
| R216.md | d6cbd61167bf884e8b76056ecdfd6d3f44416e67 | R216-h20.md | R217 §1 and R218 projected angle, R233-high-pressure → B151 §2, R253 quarter projection. |
| R216.py | 5d2cca9ba80d09545af8b6477c6991d224646819 | R216-h20.py | R217 §1 and R218 projected angle, R233-high-pressure → B151 §2, R253 quarter projection. |
| R217.md | 8cdb391d621cbabb12663366f479670cedfba719 | R217-h20.md | B128 §§1–2 high support .38–.62 → B135; R234-high-pressure → B151 §2; R255 §§2–3 and R258 §3 quarter projection. |
| R217.py | 51576eeb3fdeb1b075a2aee1697177f085501efe | R217-h20.py | B128 §§1–2 high support .38–.62 → B135; R234-high-pressure → B151 §2; R255 §§2–3 and R258 §3 quarter projection. |
| R218.md | 7e7293f4d637e25cd6aac60567374d848743475c | R218-h20.md | B128 §1 and G180a low support .38–.62 → B135; R218.py remains original. |
| R219.md | 357a788f93be4c10356cc91593a49ba68155f3a9 | R219-h20.md | B126 via R219–220 nonlinear alternative ONLY; R221. B128 uses the linear account, not this price. R220.py remains original. |
| R219.py | 3a017817366a9900d4024de8cdaefcd17bab1073 | R219-h20.py | B126 via R219–220 nonlinear alternative ONLY; R221. B128 uses the linear account, not this price. R220.py remains original. |
| R221.md | 75c22d86c285178fed4b2a94fe3a343d73c6ab94 | R221-h20.md | B126 nonlinear alternative ONLY; R231-high-pressure cites support extension. |
| R222.md | d79a02a503fb1e8df1dc8bd123bfdf1d748d603f | R222-h20.md | B129 and B132 historical small-T reserve; R228 contrasts old assumptions, does not require a small-T assumption. |
| R223.md | b9e44035c2d2de3124a450bb2855717d74b99fe1 | R223-h20.md | B129; R224 and R225 §3 prior shoulder derivatives, history only for R228. |
| R223.py | c18d217f9407f23366ec8e89dc97d4d51236ba00 | R223-h20.py | B129; R224 and R225 §3 prior shoulder derivatives, history only for R228. |
| R224.md | 823c042b135b602bf61e03566204175dd0b21322 | R224-h20.md | R225 §4 / R226 clipped-shoulder credit, historical for the unconditional R228 variant. |
| R224.py | 1b50a56e652b3e2cceec0fca60f02b07aeb9fd64 | R224-h20.py | R225 §4 / R226 clipped-shoulder credit, historical for the unconditional R228 variant. |
| R225.md | 8143e3c3f4b3e7d3326c06f5ac3be125c468ebdb | R225-h20.md | B132 §1/B133 via R226, T≤.20 history; R228 uses R227 instead. |
| R226.md | 475a1e53cbc474a4fdd00ed767c21dbe0943928e | R226-h20.md | R228 opening corrected angular normalization nd^5(d−vn), and B132 §1/B133. R226.py remains original. |
| R227.md | c9c821c41448db6509a3c87876500ef0ee6ddef9 | R227-h20.md | B135 opening and R228 uniform all-T Ef<.50892 with 4 tiers; R227.py/.txt remain original. R228.py uses G179-data.md, G176-data.md in order. |
| R229.py | de672bc4cfaa476861604801c7dedadf2adcfcf4 | R229-h20.py | R229-high-pressure radial nodes in R231/232-high-pressure → B151 §2; existing prose alias. |
| R230.py | 549c7198c650b4903fc1b61521b4626fbac95712 | R230-h20.py | R230-high-pressure outer clipping s≥4 and R230a-high-pressure → B151 §2; R248 quarter. Existing prose alias. |
| R235.md | c0b986efa3510a811410ffa2dd16c11e9eceed18 | R235-h20.md | Standalone signed-tube derivative, projected R216/R233 extension; no required B151/180 direct citation found. |
| R236.py | 35082541288dfff5e18838f6e0e46cfc77c7c1ec | R236-h20.py | R236-high-pressure single signed radial comparison companion. No required B151/180 direct citation found. |

## Negative checks

No later-only work-directory file at the archived H23 (fb4121092518699f59dfe801e0fa12174a43d48d), H24 (f5bd3eaa86711b3bc66f63e5ff8a9e02792eb356), or H25 (a3970000aa4cb338d3c239bd363426a5a344b50d) snapshots changed blob SHA at the comparison tip; all observed differences are covered above. H22 T207 was substantively extended by H23; use the later completed version. Old H18–H19 B155/156, R180, T178/179 and H17 B136/G189/T165 revisions are not aliases for current quarter checks. Intentionally amended versions at H20 are the reference. R219–221's nonlinear account does not stack on top of B128. For the later T133 windows use Rank R216, not R216-high-pressure; for the quarter projection use Reflections R216-h20. The same distinction applies to the two R227s: the latter Rank sign lemma cannot supply the uniform shoulder mean.
