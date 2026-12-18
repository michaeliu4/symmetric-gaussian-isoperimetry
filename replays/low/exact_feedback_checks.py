"""Run the independently transcribed feedback formulas with rational bounds.
Every arithmetic operation uses Fractions; square/cube roots are bracketed
between consecutive multiples of 10^-40 by exact integer nth roots.
The Gaussian quadrature diagnostic is deliberately excluded.
"""
from pathlib import Path
source=Path(__file__).with_name('feedback_checks.py').read_text()
source=source.split('# The two explicit elementary Gaussian integrals')[0]
source=source.replace('import mpmath as mp','import rational_interval as mp')
exec(compile(source,'feedback_checks.py [rational intervals]','exec'))
print('Exact rational interval feedback and T257 endpoint certificate: PASS')
