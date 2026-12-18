from cached import *
import io,contextlib
f=next(pathlib.Path('../outer').glob('G108-*replay.py'))
g=module(f)
out=io.StringIO()
t=time.process_time()
with contextlib.redirect_stdout(out):g['run']([g['ROWS'][0]])
print('CPU seconds',time.process_time()-t)
print(out.getvalue())
assert out.getvalue() in pathlib.Path('fast.log').read_text()
print('first row matches')
