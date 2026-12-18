"""Arithmetic side checks and ledger reconciliation. Only the Python standard library."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from hashlib import sha256
import re,json,sys,math
if not __debug__:raise RuntimeError("not safe under -O")
def digest(p):return sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_bytes())
def records(p):return list(map(json.loads,Path(p).read_text().splitlines()))
def side_checks(jobs):
    # R184 affine tiers with y=a/b.
    lo,hi,b=map(F,['.1431','.21727','.25342'])
    assert 47*lo**2+b*lo<1
    roof=lambda y:F('1.291')-F('.95')*(y-F('.84'))
    assert hi/b>F('.84') and 27*hi**2>roof(hi/b)
    assert roof(F('.87'))>F('1.256') and roof(F('.90'))>F('1.207')
    u=F(1,2**53)
    assert (1-u)**64*(1+512*u)>1 and (1+u)**8-1<16*u
    assert F(float('.25082999999'))<F('.25083') and F(float('.25342000001'))>b
    for t in ('.69','.71','.73'):
        assert F(float(t)*float('.2508299'))<F(t)*F('.25083')
    assert F('.248034')-F('.002199')<F('.245836')<F('.250232')<F('.248034')+F('.002199')
    powers=[('15','-.5','.2581988897471611'),('1.75','.18','1.1059789184343471'),('1.75','-.70','.6758858679716275'),
            ('1.015','1.82','1.0274677445588032'),('1.18','1.82','1.3515286403384088'),
            ('2','-.70','.6155722066725'),('2','.18','1.1328838852958')]
    for a,q,c in powers:
        a,q=F(a),F(q);z=F(float(c))
        d=F('1e-12') if a==2 else z*16*u
        assert (z-d)**q.denominator<a**q.numerator<(z+d)**q.denominator
    radii={15:F('.140000001'),30:F('.372'),32:F('.340000001')}
    for n,r in radii.items():
        for q in map(F,['-.7','.18','1.82']):
            bq=F(1)
            for k in range(n+1):bq*=abs(q-k)/(k+1)
            assert bq*r**(n+1)/(1-r)<F('1e-13' if n==30 else '3e-14')
    for j in jobs:
        p=j['program'];args=j['args']
        if p in ['T203','T205']:continue
        for a,b in zip(args[1:11:2],args[2:11:2]):
            low=F(float(a)-1e-12);high=F(float(b)+1e-12)
            assert F(a)-F('2e-12')<=low<F(a)<=F(b)<high<=F(b)+F('2e-12')
        code=(Path('inputs')/(p+'.cpp')).read_text()
        if code.count('powt(')>1:
            n=int(re.search(r'A powt.*?for\(int j=(\d+);',code).group(1))
            center=F('1.75') if n==30 else F(2 if p=='B203-seam' else 1)
            assert max(abs(low/center-1),abs(high/center-1))<=radii[n]
    # R202 section 3, including the chart change for the exceptional command.
    radial=list(map(F,'0 .2 .33 .5 .6 .7 .72 .73 .76 .77 .8 .84 .87 .892 .90 .94'.split()))
    es=[tuple(map(F,r.split())) for r in ['0 .0426','.0068 .1136','.1088 .177',
              '.124 .216666666668','.216666666666 .592','-.0153333333334 0','-.212 -.0153333333333']]
    assert 47*F('.1458')**2<1
    for k in [0,1]:
        tag=['R202-low:','R202:'][k]
        current=[j for j in jobs if j['id'].startswith(tag)]
        expected={10000+100*i+10*m+g for i in range(12) for m in range(7) for g in range(2)}-{11100}
        if k:expected={11100}|{10000*z+100*i+10*m+g for z in range(1,5) for i in range(12,13+(z>1)) for m in range(7) for g in range(2)}
        assert {int(j['args'][0]) for j in current}==expected and len(current)==len(expected)
        for j in current:
            assert j['program']==['R201','R202'][k]
            a=j['args'];v=int(a[0]);z=v//10000;i=v//100%100+(z>1);m=v//10%10;g=v%10
            coords=tuple(map(F,a[1:11])); t=['0 .18','.18 .69'][g]
            assert coords[:6]==tuple(map(F,(t+' .105 .69 '+['.30 .38','.1458 .38'][k]).split()))
            assert coords[6:8]==es[m] and list(coords[8:])==radial[i:i+2]
    assert Counter(j['program'] for j in jobs)=={
        'T201c':105,'R201':363,'R202':99,'T199b':1,'R199':162,'T199':23,'T200':42,'R200':504,
        'T204':26,'T206':112,'T203':1,'T205':1,'B201-seam':8,'B203-seam':14,
        'R196':104,'R197':52,'R198':216,'T192':3,'T193':2,'T194':1,'T195':6,'T197':8,'T198':4}
def verify(out,partial=False):
    jobs=read('inputs/jobs.json')
    side_checks(jobs)
    print('PASS aperture, error factors, powers, seed padding, R202 sectors, job counts')
    if '--sources' in sys.argv:
        import prepare
        assert jobs==prepare.jobs()
        for p,h in read('inputs/original.json').items():
            src=prepare.src/(p+'.cpp')
            assert digest(src)==h and prepare.generate(p,src)==(Path('inputs')/src.name).read_text()
        print('PASS argument extraction, original hashes and regenerated sources')
    jmap={j['id']:j for j in jobs}
    assert len(jmap)==len(jobs)==1857
    env=read(out/'environment.json')
    for p,h in env['inputs'].items():assert digest(p)==h,p
    assert set(env['inputs'])=={str(p) for p in Path('inputs').glob('*.cpp')}|{'monitor.hpp','psd.hpp','directed.hpp','inputs/jobs.json'}
    required=['-std=c++20','-O3','-fno-fast-math','-ffp-contract=off','-frounding-math','-ftrapping-math','-I.']
    assert env['flags']==required
    valid=set()
    for b in records(out/'build.jsonl'):
        assert b['selftest']==dict.fromkeys(['invalid','divide','overflow','underflow'],99)
        sanitizer=['-fsanitize=signed-integer-overflow,float-cast-overflow','-fno-sanitize-recover=all']
        assert b['flags']==required+(sanitizer if b['program'] in ['T203','T205'] else [])
        valid.add((b['program'],b['binary']))
    data=records(out/'receipts.jsonl') if (out/'receipts.jsonl').exists() else []
    seen=set();totals=Counter();mins={};families=defaultdict(Counter);depth=0
    for r in data:
        name=r['program'];j=r['id']
        assert j not in seen and all(r[k]==v for k,v in jmap[j].items())
        seen.add(j)
        assert (name,r['binary']) in valid and r['status']==0 and 0<r['seconds']<1e6
        lines=[x.split() for x in r['stdout'].splitlines()]
        status='nearest gradual flags=0'
        row=Counter(jobs=1)
        if name in ['T203','T205']:
            assert r['monitor']==status
            assert [(int(x[0]),int(x[1])) for x in lines]==[(i,k) for i in range(5 if name=='T203' else 13) for k in (0,1,2,3,5,6)]
            for x in lines:
                assert len(x)==6 and 0<=float(x[5])<1e6
                vis,sk,dp=map(int,x[2:5])
                roots=14 if name=='T205' and int(x[1])<4 else 7
                assert vis>=roots and (vis+roots)%2==0 and 0<=sk<=(vis+roots)//2 and 0<=dp<=60
                row.update(grid_rows=1,grid_visits=vis)
        else:
            assert len(lines)==1 and lines[0][0]=='1'
            x=lines[0]
            visits,positive,empty,d=map(int,x[1:5])
            assert 0<=d<=69 and positive>=0 and empty>=0 and visits==2*(positive+empty)-1
            assert sum(int(z.split(':')[1]) for z in x[5:-1])==(visits-1)//2
            assert 0<=float(x[-1])<1e6
            m=re.fullmatch(status+r' checks=(\d+) min_det=(\S+) min_c=(\S+)',r['monitor'])
            assert m
            checks=int(m[1]);assert checks>=positive
            for k,v in [('det',m[2]),('c',m[3])]:
                number=float.fromhex(v);assert math.isfinite(number)
                if checks:
                    assert number>0
                    if k not in mins or number<mins[k]['value']:mins[k]=dict(value=number,hex=v,id=j)
                else:assert number==0
            depth=max(depth,d)
            row.update(affine_visits=visits,positive=positive,empty=empty,psd_passes=checks)
        family='R202-low' if j.startswith('R202-low:') else name
        families[family].update(row);totals.update(row)
    if {'T201c:65','LARGE16:T201c-pilot'}<=seen:
        a,b=(next(r for r in data if r['id']==key) for key in ['T201c:65','LARGE16:T201c-pilot'])
        assert a['args']==b['args'] and a['monitor']==b['monitor']
        assert a['stdout'].split()[:-1]==b['stdout'].split()[:-1]
    summary=dict(complete=len(seen)==len(jobs),totals=totals,deepest_affine_leaf=depth,
                 minima=mins,by_program=dict(sorted(families.items())))
    print(json.dumps({k:v for k,v in summary.items() if k!='by_program'},indent=1))
    if not partial:
        assert seen==jmap.keys() and totals['grid_rows']==108 and not (out/'failures.jsonl').exists()
        (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
if __name__=='__main__':verify(Path('results'),'--partial' in sys.argv)
