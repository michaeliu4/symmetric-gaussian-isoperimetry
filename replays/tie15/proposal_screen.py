import ctypes
from pathlib import Path
class Pair(ctypes.Structure):
 _fields_=[("a",ctypes.c_double),("h",ctypes.c_double)]
lib=ctypes.CDLL(str(Path(__file__).with_name("proposal_screen_native.so").resolve()))
COUNTS={'V219': 9, 'V222a': 11, 'V222b': 12, 'V225a': 11, 'V225b': 12}
def get(name):
 f=getattr(lib,"screen_"+name);n=COUNTS[name];f.argtypes=[ctypes.c_double]*n;f.restype=Pair
 def screen(*args):
  v=f(*(tuple(args)+(0.,)*(n-len(args))));return v.a,v.h
 return screen
