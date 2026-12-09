"""Normalize a univariate integer M4 matrix only by units supported on D."""
from pathlib import Path
import io,struct,math
from flint import fmpq_poly

def normalize_localized_M4(path,D):
 f=io.BytesIO(Path(path).read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B
 cols=[];scales=[]
 for j in range(ns+nt):
  key,n=r32(),r32();raw={}
  for _ in range(n):
   row,nn=r64(),r32();dd={}
   for _ in range(nn):
    e,ln=r32(),r32();dd[e]=int(f.read(ln))
   raw[row]=fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])
  vals=list(raw.values());h=vals[0]if vals else fmpq_poly([1])
  for v in vals[1:]:
   h=h.gcd(v)
   if h.degree()==0:break
  allowed=fmpq_poly([1]);rest=h
  while rest.degree()>0:
   g=rest.gcd(D)
   if g.degree()==0:break
   allowed*=g;rest,rr=divmod(rest,g);assert not rr
  normalized={}
  for row,v in raw.items():
   z,rr=divmod(v,allowed);assert not rr;normalized[row]=z
  lc=math.lcm(*(int(c.denominator)for v in normalized.values()for c in v.coeffs()))
  content=math.gcd(*(abs(int(c*lc))for v in normalized.values()for c in v.coeffs())) or 1
  cols.append({(row,e):int(c*lc)//content for row,v in normalized.items()for e,c in enumerate(v.coeffs())if c});scales.append({'source_key':key,'removed_allowed_q_polynomial':[str(c)for c in allowed.coeffs()],'integer_multiplier':lc,'integer_content':content})
 assert not f.read();
 return ns,nt,cols,scales
