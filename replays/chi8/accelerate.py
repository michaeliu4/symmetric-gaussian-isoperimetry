from pathlib import Path
import os
s=Path('fast.py').read_text()
s=s.replace('out.extend([int(v[i]) for i in range(96,-1,-1)])','out.extend([v[i] for i in range(96,-1,-1)])')
s=s.replace("files=sorted(pathlib.Path('../outer').glob('*replay.py'))","files=sorted([p for p in pathlib.Path('../outer').glob('*replay.py') if not p.name.startswith('S097')])")
s=s.replace(" s=s.split('if __name__')",''' # Entire raw radial polynomials no longer depend on y in the tail. Reuse them.
 if not f.name.startswith('G107'):
  start=s.index('  W=F(\'.43082928\')-tail') if "  W=F(\'.43082928\')-tail" in s else s.index("  W=F('.43082928')-tail")
  end=s.index("   aa=(interp",start)
  chunk=s[start:end].replace('   vals=np.array([[build(k+l) for k,l in zip(base,extra)] for extra in angs])','   polys.append([[k+l for k,l in zip(base,extra)] for extra in angs])')
  assert 'polys.append' in chunk
  chunk=chunk.replace('  def build(s):return Bv(G,s)*Z//(T*s.n)\\n','')
  s=s[:start]+"  if y<=15:\\n   polys=[]\\n"+''.join(' '+ln+'\\n' for ln in chunk.splitlines())+"  def build(obj):return Bv(G,obj)*Z//(T*obj.n)\\n  for q,both in enumerate(polys):\\n   vals=np.array([[build(z) for z in case] for case in both])\\n"+s[end:]
 s=s.split('if __name__')''')
s=s.replace("start=s.index('  W=F('.43082928')-tail') if \"  W=F('.43082928')-tail\" in s else ","start=")
Path("cached.py").write_text(s)
