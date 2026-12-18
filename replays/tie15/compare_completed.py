from pathlib import Path
import json
summary=[]
for name in ['V219','V222a','V222b','V225a','V225b']:
    text=Path(name+'.py.repaired.out').read_text()
    if name=='V225a':
        text=Path(name+'.py.replay.out').read_text()+text
        Path('V225a.complete.out').write_text(text)
    old=Path('originals',name+'.out').read_text()
    aa=[l.split() for l in text.splitlines()];bb=[l.split() for l in old.splitlines()]
    assert len(aa)==len(bb),(name,'row count',len(aa),len(bb))
    assert all(len(r)==6 for r in aa),(name,'non-result text')
    assert all(a[:4]==b[:4] for a,b in zip(aa,bb)),(name,'region/depth/leaf mismatch')
    r={'certificate':name,'rows':len(aa),'leaves':sum(int(x[2]) for x in aa),'maximum_depth':max(int(x[3]) for x in aa),'min_printed_A':min(float(x[4]) for x in aa),'min_printed_sign':min(float(x[5]) for x in aa),'archive_bytes_equal':text==old,'region_leaf_depth_rows_identical':True,'max_printed_difference':max(abs(float(a[j])-float(b[j])) for a,b in zip(aa,bb) for j in [4,5])}
    assert r['min_printed_A']>1e-5 and r['min_printed_sign']>1e-5
    summary.append(r);print(json.dumps(r),flush=True)
Path('completed-comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
