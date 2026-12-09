"""Fresh original M4 matrices over QQ(q), with every scalar normalization recorded."""
from pathlib import Path
import json,itertools,functools,struct,math,hashlib,time
from flint import fmpq,fmpq_mpoly_ctx
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources

def export_curve_M4(ROOT,inp,output,boundary=True,linear_targets=None):
 start=time.monotonic();split_input=ROOT/'research_inputs'/(Path(inp['split_verifier']).stem.removeprefix('verify_')+'.json');parent=json.loads(split_input.read_text())
 for key in ['family_input','quadric_input']:assert parent[key]==inp[key]and hashlib.sha256((ROOT/parent[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
 data=fresh_mu3_curve_sources(ROOT,inp);nv=8 if boundary else 9;ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('u'+str(j)for j in range(nv)));q,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);cs=-min(e for ts in data['C_coefficients'].values()for m,e,c in ts);qshifts=[]
 def terms(ts,shift):
  dd={}
  for m,e,c in ts:
   if boundary and m[8]:continue
   mm=(int(e)+shift,)+tuple(m[:nv]);assert mm[0]>=0;dd[mm]=dd.get(mm,fmpq(0))+fmpq(c)
  return ctx.from_dict(dd)
 C=[[zero]*12 for _ in range(12)]
 for key,ts in data['C_coefficients'].items():
  i,j=map(int,key.split(','));C[i][j]=terms(ts,cs);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 Q=[]
 for r in data['quadric_coefficients']:
  shift=-min(e for m,e,c in r['terms']);qshifts.append(shift);Q.append(terms(r['terms'],shift))
 P=pf(tuple(range(6)));assert P and sum((u[j]*P.derivative(j+1)for j in range(nv)),zero)==3*P
 pairs=list(itertools.combinations_with_replacement(range(nv),2));pfsets=list(itertools.combinations(range(12),8));polys=[a*u[i]*u[j]for a in Q for i,j in pairs]+[pf(ix)for ix in pfsets];ns=len(polys);assert ns==(1035 if boundary else 1170)
 if linear_targets is None:linear_targets=list(u)
 else:linear_targets=[ctx.from_dict({tuple(m):fmpq(c)for m,c in row})for row in linear_targets]
 polys+=[P*v for v in linear_targets];out=Path(output);scales=[]
 with out.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,ns,len(linear_targets)))
  for j,poly in enumerate(polys):
   dd=poly.to_dict();lc=math.lcm(*(int(c.denominator)for c in dd.values()));scales.append(lc);groups={}
   for m,c in dd.items():
    row=sum(int(e)<<(4*k)for k,e in enumerate(m[1:]));groups.setdefault(row,[]).append((int(m[0]),int(c*lc)))
   f.write(struct.pack('<II',j if j<ns else 10000+j-ns,len(groups)))
   for row,ts in sorted(groups.items()):
    f.write(struct.pack('<QI',row,len(ts)))
    for e,c in ts:
     assert 0<=e<256;ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
 return {'boundary_U8_zero':boundary,'source_columns':ns,'target_columns':len(linear_targets),'C_common_q_exponent_shift':cs,'Q_individual_q_exponent_shifts':qshifts,'column_integer_multipliers':scales,'target_linear_polynomials':[str(v)for v in linear_targets],'Euler_identity_verified':True,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'bytes':out.stat().st_size,'seconds':time.monotonic()-start}
