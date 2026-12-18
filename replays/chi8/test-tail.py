from tailfast import *
import cProfile,pstats
testfile=next(pathlib.Path('../outer').glob('G115-*replay.py'))
g=module(testfile)
pr=cProfile.Profile()
t=time.process_time()
try:pr.runcall(g['run'],[g['ROWS'][0]])
finally:
 print('seconds',time.process_time()-t)
 pstats.Stats(pr).sort_stats('tottime').print_stats(12)
