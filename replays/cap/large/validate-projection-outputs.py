from pathlib import Path
import ast,re,json
r=Path(__file__).resolve().parent;results={}
for name,count in [('R291.py',12),('R293.py',11),('R293b.py',6),('R293c.py',8),('R293d.py',4),('R292K.py',32)]:
    lines=[x for x in (r/(name+'.out')).read_text().splitlines() if x.strip()]
    assert len(lines)==count,(name,len(lines),count)
    vals=[]
    for line in lines:
        m=re.match(r'^(?:(True|False)\s+)?(\([^)]*\))\s+(.*)$',line);assert m,(name,line)
        value=ast.literal_eval(m.group(3))
        if name=='R293c.py':
            assert len(value)==7
            z=[v[0]+c for v,c in zip(value,[30000,0,-20000,-40000,-60000,-60000,-60000])]
            assert min(z)>0,(name,z);vals.extend(z)
        else:
            assert value[0]>0,(name,value);vals.append(value[0])
    results[name]={'rows':count,'least_final_margin_units_1e7':min(vals)}
assert results['R291.py']['least_final_margin_units_1e7']==13334
assert results['R293.py']['least_final_margin_units_1e7']==7851
assert results['R293b.py']['least_final_margin_units_1e7']==15622
assert results['R293d.py']['least_final_margin_units_1e7']==2601
(r/'projection-verdicts.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
