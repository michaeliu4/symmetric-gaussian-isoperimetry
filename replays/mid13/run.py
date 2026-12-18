import subprocess,time,json,os
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
results=[]
for name in ['G280.py', 'G281.py', 'G282.py', 'S99t.py', 'V243.py', 'R229.py', 'R230.py', 'T222e.py']:
 start=time.time()
 with open(name+'.log','w') as out:
  result=subprocess.run(['python3','-u',name],stdout=out,stderr=subprocess.STDOUT)
 results.append(dict(script=name,code=result.returncode,seconds=time.time()-start))
 Path('results.json').write_text(json.dumps(results,indent=2))
 print(results[-1],flush=True)
