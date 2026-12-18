"""Independent exact checks of calibration joins and analytic constants.

The original V174/V176 runs are retained as V174.out/V176.out. This file
checks the V176 integer output, not its rounded floating displays.
All numerical decisions below use Fraction and integer square roots.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import ast, hashlib, json

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
q = F
checks = []

def positive(name, value):
    assert value > 0, (name, value)
    checks.append((name, str(value), float(value)))

def sqrt_interval(x, scale=10**40):
    a = isqrt(x.numerator*scale**2//x.denominator)
    assert a*a*x.denominator <= x.numerator*scale**2
    assert (a+1)**2*x.denominator > x.numerator*scale**2
    return q(a, scale), q(a+1, scale)

def atan_interval(x, n=60):
    # An alternating-series enclosure, including its next term.
    s = sum((-1)**j*x**(2*j+1)/q(2*j+1) for j in range(n))
    nxt = (-1)**n*x**(2*n+1)/q(2*n+1)
    return min(s,s+nxt), max(s,s+nxt)

# Independently certify the two decimal pi endpoints used in V174.
a,b = atan_interval(q(1,5))
c,d = atan_interval(q(1,239))
positive('pi lower', 16*a-4*d-q('3.14159265358979323846264338327950288'))
positive('pi upper', q('3.14159265358979323846264338327950289')-(16*b-4*c))

# Close V174's simultaneous continuity bootstrap from its exact anchors.
db = max(q('.252')-q('.25083684'),q('.25341739')-q('.252'))
for name,left,right in [
    ('p lower',q('.4516')-q('.30')*db,q('.451')),
    ('p upper',q('.453'),q('.4524')+q('.30')*db),
    ('rho lower',q('.558')-q('.08')*db,q('.557')),
    ('rho upper',q('.559'),q('.5583')+q('.08')*db),
    ('Delta rho lower',q('.00018712')-q('.25341739')*q('.00039')*db,q('.000186')),
    ('Delta rho upper',q('.000188'),q('.00018714')+q('.25341739')*q('.00039')*db),
    ('Delta p lower',q('.00074220')-q('.00039')*db,q('.000741')),
    ('Delta p upper',q('.000744'),q('.00074221')+q('.00039')*db),
    ('gamma lower',q('.2521279503')-q('.53')*q('.001294')**2/2,q('.25212748')),
    ('gamma upper',q('.25212797'),q('.2521279504')+q('.53')*q('.000130')**2/2),
    ('C lower',q('.5702066725')-q('.32')*q('.001294')**2/2,q('.57020639')),
    ('C upper',q('.57020668'),q('.5702066727')+q('.32')*q('.000130')**2/2),
    ('W bootstrap',q('.0001'),q('.05')*db),
]: positive(name,left-right)

# V176's two slots, 10 radial pieces, 8 by 8 boxes each: 1280 boxes.
rows=[]
for line in (HERE/'V176.out').read_text().splitlines()[1:]:
    start, values=line.split(' ',1)
    rows.append((q(start),ast.literal_eval(values)))
assert len(rows)==10
assert [r[0] for r in rows] == list(map(q,['.77','.80','.84','.87','.90','.94','.966','1','1.06','1.14']))
ceiling=[4084,14606,28211,8821,9285,-190100,3278,-209400]
maximum=[max(v[j] for _,v in rows) for j in range(8)]
assert all(m<=c for m,c in zip(maximum,ceiling)),maximum

# Primitive slot cap and its K price, at the actual angular endpoint.
t=q('.575'); v0,v1=sqrt_interval(1-t*t)
u0,u1=sqrt_interval(q(1,15))
xl=t**3+q('.125')*(1-t*t)*v0
positive('slot cap excludes .575',xl-u1)
positive('V176 primitive price',q('.00834')-q('.38')*(u1-q('.25'))*(6*t-3*xl))
positive('shoulder starts after upper anchor',q('.25820')-u1)
positive('lower stationary radius > .94',1-q('.94')**2-q('.25341739')*u1*q('.94'))
positive('V176 b chi lower input',q('.25083684')*q('.25')-q('.062709'))
positive('V176 b chi upper input',q('.065433')-q('.25341739')*u1)
positive('V176 reference clip inactive',q('2.10')-q('1.32')*q('.575'))

# B189's coarse aperture and bootstrap, before its exact polynomial tests.
P=q('.254'); B=P*P
omega=P/q('4.48'); q0=2*q('1.12')*P*P/(2-q('1.25')*P)
C=q('.16')*q('.39')+(q0+omega+(omega+P*q('.40'))**2/4)*q('.32')
theta=(2*B+2*omega+P*q('.40'))/(1-B/2)
positive('VA + Lambda < .39',q('.39')-(q('.318')+B))
positive('L < .294',q('.294')-q('.87')*q('.88')*(q('.318')+B))
positive('Q > .9148',1-B*q('1.32')-q('.9148'))
positive('C < .11004',q('.11004')-C)
positive('theta < .356',q('.356')-theta)
# 2h <= C/delta + theta sqrt(.16h); monotonic beyond h=.077.
_,rh=sqrt_interval(q('.16')*q('.077'))
positive('h < .077',2*q('.077')-C/(1-B/2)-theta*rh)
_,sh=sqrt_interval(q('.077')); _,sw=sqrt_interval(q('.16'))
m2=1-B*q('1.32')-B*(sh+sw)**2
positive('Es > .93',m2-q('.93')**2)
positive('mu lower .09',q('.25083')*q('.5')*q('.93')**3-q('.09'))
positive('mu lower .17 on y>=.90',q('.25083')*q('.9')*q('.93')**3-q('.17'))
positive('mu upper .40',q('.40')**2*(1-B*q('1.32'))-P*P*q('1.98'))

# B204 uses a uniform worst-case rank cap 1.298 on its whole y window.
P=q('.25342'); B=P*P*q('.87'); DD=q('.298')+B
for ratio,floor,label in [(q('.7656'),q('.948'),'high'),(q('.3432'),q('.958'),'low')]:
    L=ratio*DD
    Q=1-B-P*P*L
    _,w=sqrt_interval(L/2)
    positive('B204 Es '+label,Q-P*P*(sh+w)**2-floor**2)
    positive('B204 Q '+label,Q-q('.9267'))
    positive('B204 mu .372 '+label,q('.372')**2*Q-P*P*q('1.98'))
assert q('.948')**3==q('.851971392')
assert q('.958')**3==q('.879217912')
positive('a window lower y',q('.201')-q('.79')*q('.25342'))
positive('a window upper y',q('.87')*q('.25083')-q('.21820'))

files=['V174.md','V174.py','V176.md','V176.py','B189-GLOBAL-T175-MEAN-K16.md','B189-mean.py','B204.md','B204-low2.py','B204-high2.py','B155-QUARTER-SUPPORT-MEAN.md','B155-majorant.py']
result={'status':'PASS','strict_exact_checks':len(checks),'checks':checks,
        'V176_exact_output_maxima':maximum,'V176_boxes':1280,
        'source_sha256':{name:hashlib.sha256((BASE/'src'/name).read_bytes()).hexdigest() for name in files}}
(HERE/'check-calibration.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',len(checks),'strict rational checks; V176 maxima',maximum)
