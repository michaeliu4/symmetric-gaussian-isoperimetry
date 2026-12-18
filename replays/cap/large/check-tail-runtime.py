from pathlib import Path
import subprocess,time,json
r=Path(__file__).resolve().parent
for name in ['T208','T209','T210']:
    s=(r/(name+'.cpp')).read_text()
    old='return {I((LQ(N)*N)/x.b),I((LQ(N)*N+x.a-1)/x.a)};'
    new='auto lo=(LQ(N)*N)/x.b; auto hi=(LQ(N)*N+x.a-1)/x.a; assert(lo>=0 && hi<=numeric_limits<I>::max()); return {I(lo),I(hi)};'
    assert old in s;s=s.replace(old,new)
    p=r/(name+'-checked.cpp');p.write_text(s)
    with (r/(name+'-checked.compile.log')).open('w') as f:
        c=subprocess.run(['c++','-std=c++20','-O1','-ffp-contract=off','-fsanitize=undefined','-fno-sanitize-recover=all','-I'+str(r/'shim'),str(p),'-o',str(r/(name+'-checked'))],stdout=f,stderr=f)
    assert c.returncode==0
    with (r/(name+'-checked.out')).open('w') as out,(r/(name+'-checked.err')).open('w') as err:
        p=subprocess.run([str(r/(name+'-checked')),'0','5'],stdout=out,stderr=err)
    assert p.returncode==0
    oldrows=[x.split()[:5] for x in (r/(name+'.replay.out')).read_text().splitlines()]
    newrows=[x.split()[:5] for x in (r/(name+'-checked.out')).read_text().splitlines()]
    assert oldrows==newrows
    print(name,'checked inverse narrowing and UBSan pass, counts identical',flush=True)
