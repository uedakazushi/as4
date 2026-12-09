"""Original curve homogeneous M4 after the globally necessary two linear equations."""
from pathlib import Path
import json,itertools,functools,struct,math,hashlib,time
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from flint import fmpq,fmpq_mpoly_ctx

def export_polynomial_full_M4(ROOT,inp,output):
 parent=json.loads((ROOT/'research_inputs'/(Path(inp['split_verifier']).stem.removeprefix('verify_')+'.json')).read_text())
 for key in ['family_input','quadric_input']:
  assert parent[key]==inp[key] and hashlib.sha256((ROOT/parent[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
 st=time.monotonic();data=fresh_mu3_curve_sources(ROOT,inp);ctx=fmpq_mpoly_ctx.get(('q','u0','bb','u4','u5','u6','u7','u8'));q,u0,b,u4,u5,u6,u7,u8=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
 a=((3*q-14)*b-(128*q+8)*u5-(14*q+4)*u6+2*u8)/34
 U=[u0,12*a+5*b,7*a+3*b,-q*a-18*q*u5-2*q*u6,u4,u5,u6,u7,u8];variables=[u0,b,u4,u5,u6,u7,u8]
 assert not(3*q*U[1]-5*q*U[2]+U[3]+18*q*U[5]+2*q*U[6])
 assert not(-4*U[1]+(q+2)*U[2]+7*U[3]-(2*q+8)*U[5]-4*U[6]+2*U[8])
 def terms(ts,shift):
  out=zero
  for m,e,c in ts:
   v=ctx.constant(fmpq(c))*q**(int(e)+shift)
   for j,k in enumerate(m):
    if k:v*=U[j]**int(k)
   out+=v
  return out
 cs=-min(int(e)for ts in data['C_coefficients'].values()for m,e,c in ts);C=[[zero]*12 for _ in range(12)]
 for key,ts in data['C_coefficients'].items():
  i,j=map(int,key.split(','));C[i][j]=terms(ts,cs);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 P=pf(tuple(range(6)));assert sum((v*P.derivative(j+1)for j,v in enumerate(variables)),zero)==3*P
 Q=[terms(r['terms'],-min(int(e)for m,e,c in r['terms']))for r in data['quadric_coefficients']];polys=[z*variables[i]*variables[j]for z in Q for i,j in itertools.combinations_with_replacement(range(7),2)]+[pf(ix)for ix in itertools.combinations(range(12),8)];ns=len(polys);assert ns==915;polys += [P*v for v in variables];scales=[]
 p=Path(output)
 with p.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,ns,7))
  for j,poly in enumerate(polys):
   dd=poly.to_dict();lc=math.lcm(*(int(c.denominator)for c in dd.values()));scales.append(lc);groups={}
   for m,c in dd.items():
    row=sum(int(e)<<(4*k)for k,e in enumerate(m[1:]));groups.setdefault(row,[]).append((int(m[0]),int(c*lc)))
   f.write(struct.pack('<II',j if j<ns else 10000+j-ns,len(groups)))
   for row,ts in sorted(groups.items()):
    f.write(struct.pack('<QI',row,len(ts)))
    for e,c in ts:
     assert 0<=e<256;ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
 meta={'status':'FRESH_QQ_FULL_HOMOGENEOUS_M4_EXPORT','source_columns':ns,'target_columns':7,'C_q_shift':cs,'source_integer_scales':scales,'binary_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size,'seconds':time.monotonic()-st}
 return meta
