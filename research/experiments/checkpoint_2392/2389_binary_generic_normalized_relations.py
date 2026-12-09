"""Normalize the original descended relation image to its first six rows."""
import sys,runpy,json,gzip,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
B,H,F=ns['B'],ns['H'],ns['F'];start=time.monotonic();R=[[ns['descended'][16*i+j]for j in range(6)]for i in range(16)]
@lru_cache(None)
def pf(ix):
 if not ix:return F.one
 return sum((R[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P;invP=F.one/P;num=[[F.zero]*6 for j in range(6)]
for i in range(6):
 for j in range(i+1,6):num[i][j]=pf(tuple(k for k in range(6)if k not in [i,j]))*(-1 if(i+j)%2 else 1);num[j][i]=-num[i][j]
normalized=[[sum((R[i][k]*num[k][j]for k in range(6)),F.zero)*invP for j in range(6)]for i in range(16)]
assert all(normalized[i][j]==F(int(i==j))for i in range(6)for j in range(6))
def ep(poly):return[[int(m[0]),str(c)]for m,c in poly.to_dict().items()]
def eb(c):return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def ef(c):return[eb(cc)for cc in [c.a.a,c.a.b,c.b.a,c.b.b]]
degree=max(max((int(m[0])for c in [q.a.a,q.a.b,q.b.a,q.b.b]for poly in [c.real,c.imag,c.den]for m in poly.to_dict()),default=0)for row in normalized for q in row)
rec={'status':'PASS','scope':'Original generic descended relation image normalized, not new regularity theorem','max_component_degree':degree,'relations':[[ef(c)for c in row]for row in normalized],'elapsed_seconds':time.monotonic()-start}
out=Path('work/2389_binary_generic_normalized_relations.json.gz');out.write_bytes(gzip.compress(json.dumps(rec,separators=(',',':')).encode(),9,mtime=0));print('PASS NORMALIZED_ORIGINAL_RELATION_IMAGE','MAXDEG',degree,'BYTES',out.stat().st_size,'SECONDS',time.monotonic()-start,flush=True)
