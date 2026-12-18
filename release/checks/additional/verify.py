#!/usr/bin/env python3
"""Check the saved non-affine runs and selected arithmetic interfaces with Python integers."""
from run import ROOT,HERE,GRID,SPLIT,BINARY,NAMES,FLAGS,F,verify_powers,prepare,counts,args,digest
from pathlib import Path
import gzip, json, sys

if not __debug__:raise SystemExit('Assertions must be enabled')
q=lambda x:F(str(x))   # Decimal literals below are converted before arithmetic.

def interfaces():
    # Reciprocal tail, the support kink and the angular shoulder.
    assert q('.377358')<1/q('2.65')<q('.377359') and 1/q('2.40')<q('.416667')
    assert q('.71333333')<q('.93')-F(13,60)<q('.71333334')
    assert q('.96')-q('.745')<F(13,60)
    assert 15*q('.258198889')**2 < 1 < 15*q('.258198891')**2 < 15*q('.25820')**2
    assert q('.14')>q('.54')*q('.25820') and 47*q('.14')**2<1
    assert q('.14')/q('.25342')>q('.55')
    assert q('1.142')**2>q('1.302')
    # Slots. For m above 1/sqrt(47), m^3+(1-m^2)^(3/2)/sqrt(46) is increasing.
    assert q('6.856')**2>47
    for m,x,cap in map(lambda v:tuple(map(q,v)),[('.56','.2582','.03512'),('.69','.38','.100')]):
        assert 47*m*m>1 and x>m**3 and 46*(x-m**3)**2<(1-m*m)**3
        g=q('.33')*q('.73')**2*((m-q('.18'))/q('.55'))**3
        assert (x-q('.18')+q('.0081')*q('6.856'))*g<cap*(m-q('.09'))**2
        assert 1-q('.56')**2>46*q('.11')**2
    assert q('.69')**2/4==q('.119025')
    t=q('.72')
    assert (1-t*t)**3>46*(q('.38')-t**3)**2
    for t,z in [(q('.72'),q('.96')),(q('.94'),q('.65')),(q('.97'),q('.65'))]:
        a=q('.25')
        assert z>a*t and (z-a*t)**2>(q('1.302')-a*a)*(1-t*t)
    # T203 p_*(z) increases with a up to .217, decreases afterwards.
    M,a,z=q('1.302'),q('.217'),q('.925')
    assert q('1.2155')-q('1.885')*(a/q('.25342')-q('.9'))<M
    t=q('.85')
    assert (q('1.885')/(2*q('.25342'))+a)**2*(1-t*t)>t*t*M
    x=(M-a*a)*(M-z*z)
    assert (M*q('.729')-a*z)**2<x<(M*q('.72901')-a*z)**2
    # Clip and ramp costs on increasing radii.
    b=q('.25342')
    assert 1-b*q('2.10')>q('.4678')
    assert q('.006')+q('.04675')*q('.62')<q('.035')
    t=q('.973')
    assert t**3>q('.92') and b*t<q('.25')
    assert 2*(1-t*t)/(1+2*t*t)>q('.0367')>q('.15')*(q('.006125')/q('.0125'))**2
    s=q('2.65')
    assert q('.1225')*q('.00342')*(1-s/4)/(1-b*s)<q('.000432')<q('.000490')
    assert q('.36')*q('.08')*q('1.225')>q('.0125')*s
    assert q('.36')*q('.08')*q('.74')>q('.0125')
    la=q('.71')**2/(2*M)
    assert la<q('.194')
    assert 4*la/3+q('1.3')*F(2,3)*(q('.71')-q('.194')*q('.40')*q('.212'))-q('1.3')**2*(q('1.427')-q('.745')**2/3)/12>q('.682')
    # Both degree-six derivative expansions intersected in B196-mixed.
    # Agreement at seven distinct rational arguments is a polynomial identity.
    for j in range(7):
        v=F(j,6)
        w=1-v
        p=q('.18')+q('.4')*v+q('.3')*v**4
        r1=2*v*(1+p*w)+v*v*((q('.4')+q('1.2')*v**3)*w-p)
        eta1=q('.2')*(1-2*v-q('.4')*v**5*(6-7*v))
        assert r1==sum(q(x)*w**k for k,x in enumerate(['1.12','4.72','-17.64','25.6','-22.5','10.8','-2.1']))
        assert eta1==sum(q(x)*w**k for k,x in enumerate(['-.12','-.56','3.6','-6.4','6','-2.88','.56']))
    # R194a. The proof supplies the moment premises, in particular T's stronger upper bound.
    fac=1+q('.373')*q('.929')
    assert fac*q('.390')>q('.525') and 1/fac<q('.745')
    assert q('.390')/q('1.229')>q('.317')
    assert q('.006325')*q('.525')>q('.003')
    assert q('.88')*(q('.318')+q('.0643'))*q('1.229')<q('.414')
    # Cube relative padding dominates three binary64 roundings incl. the padding multiply.
    u=F(1,2**53)
    assert F.from_float(1+1.e-15)*(1-u)**3>1>F.from_float(1-1.e-15)*(1+u)**3
    # Recheck both delayed factors independently of floating-point computations.
    for s,lo,hi in [('1.015','1.0274677','1.0274678'),('1.18','1.3515286','1.3515287')]:
        assert q(lo)**50<q(s)**91<q(hi)**50

def audit(out,subset):
    env=json.loads((out/'environment.json').read_text())
    assert env['flags']==FLAGS and env['monitor_sha256']==digest((HERE/'safety.hpp').read_bytes())
    assert env['environment_sha256']==digest((ROOT/'replays/guard/environment.hpp').read_bytes())
    if 'shim_sha256' in env:
        assert env['shim_sha256']==digest((ROOT/'replays/tie14/joins/shim/bits/stdc++.h').read_bytes())
    tables=json.loads((HERE/'tables/radial.json').read_text())
    for name in BINARY:
        assert tables[name]['sha256']==digest((HERE/'tables'/(name+'.dat')).read_bytes())
        assert tables[name]['generator_sha256']==digest((ROOT/'src'/(name+'.py')).read_bytes())
    vals=[]
    for name in subset:
        r=json.loads((out/(name+'.json')).read_text())
        assert r['program']==name and r['args']==args(name)
        assert r['source_sha256']==digest((ROOT/'src'/(name+'.cpp')).read_bytes())
        assert r['instrumented_sha256']==digest(prepare(name).encode())
        assert r['faults_rejected']==5
        guard='AFFINE_GUARD {"environment_ok":true,"invalid":false,"division_by_zero":false,"overflow":false,"certificate_exit":0}'
        data=(HERE/'tables'/(name+'.dat')).read_bytes() if name in BINARY else b''
        assert digest(data)==r['stdin_sha256']
        power=b''
        if name in GRID or name in SPLIT:
            power=gzip.decompress((out/(name+'.powers.gz')).read_bytes())
            assert (name=='T205')==(power==b'')
            assert r['positive_signs']>0 and r['smallest_positive_q32']>0
            guard=f"positive={r['positive_signs']} min={r['smallest_positive_q32']}\n"+guard
        assert r['guard']==guard
        assert digest(power)==r['power_sha256'] and verify_powers(power)==r['power_tests']
        raw=(out/(name+'.out')).read_bytes()
        assert r['output_sha256']==digest(raw)
        stat=counts(name,raw.decode())
        assert all(r[k]==v for k,v in stat.items()) and stat['different_from_historical']==0
        vals.append(r)
        print(name,*[r[k] for k in ['records','visits','max_depth','power_tests']],r.get('smallest_positive_q32','-'))
    print('Totals',len(vals),'programs',*(f'{sum(r.get(k,0) for r in vals)} {k}' for k in ['records','visits','power_tests','faults_rejected']))

if __name__=='__main__':
    interfaces()
    print('Checked arithmetic interfaces')
    if len(sys.argv)>1:
        audit(Path(sys.argv[1]),sys.argv[2:] or NAMES)
    else:
        saved=HERE/'results'
        if all((saved/(name+'.json')).is_file() for name in NAMES):
            audit(saved,NAMES)
        else:
            secondary=('B201-high','T205','T203')
            audit(saved,[n for n in NAMES if n not in secondary])
            audit(HERE/'results-macos',secondary)
