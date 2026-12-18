"""Run only unfinished n15–47 checks. Checkpointed at pressure-strip boundaries."""
import os, subprocess,sys,pathlib,time,fcntl
here=pathlib.Path(__file__).resolve().parent
os.chdir(here)
lock=open('.serial','a')
fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
packs=[p.name.split('-')[0] for p in sorted(pathlib.Path('../outer').glob('*replay.py')) if not p.name.startswith('S097')]
assert len(packs)==17
subprocess.run([sys.executable,'-u','fast.py',*packs],check=True)
assert len(list(here.glob('*.ok')))==201
print('All 201 checks passed.',flush=True)
