Run `python3 run_all.py` from this directory (Python needs SymPy and NumPy;
R306.js needs Node). The runner uses one process at a time and sets numerical
thread limits to one. It overwrites only its own logs. Original MD/Python/JS
files are retained unchanged in `original/`; see ORIGINAL-MANIFEST.json and
FETCH-PROVENANCE.json. The source commit is
base-edition.

The original Python scripts use exact arithmetic, but several radial run()
functions only print results. Therefore `check_radial_logs.py` separately
checks each consumer's F,G,ell,d0 ceilings and every coherent minimum.
Binary64 output conversion is allowed only with explicit slack exceeding
10^-10, much larger than conversion error for the bounded reported entries.
It does not reclassify process exit 0 as a mathematical result.

The independent audit scripts reconstruct the numerical implications from
the MD arguments. JSON files retain exact rational intervals (apart from the
explicitly described radial output-consumer check). The audit's geometric
scope and shared prerequisites are in ../../reports/earlyhigh.md. Missing
G270a/G270c references are handled only in the narrowly justified domains
of G270-reference-repair.md.
