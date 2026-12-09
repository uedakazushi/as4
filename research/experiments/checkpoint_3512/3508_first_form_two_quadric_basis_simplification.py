from pathlib import Path
import json,gzip,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3506_rational_cubic_base_quadrics.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');pc=fmpq_mpoly_ctx.get(('hh','y','t'),ordering='lex');zero=ctx.constant(0);mons=[(2,0),(1,1),(0,2),(1,0),(0,1),(0,0)]
def coefficients(q):
 dd={m:{}for m in mons}
 for m,c in q.to_dict().items():dd[m[:2]][m[2:]]=c
 return[ctx.from_dict({(0,0)+m:c for m,c in dd[k].items()})for k in mons]
def primitive(q):
 co=coefficients(q);g=None
 for c in co:
  if not c:continue
  cp=pc.from_dict({m[2:]:v for m,v in c.to_dict().items()});g=cp if g is None else g.gcd(cp)
  if g.total_degree()==0:break
 gp=ctx.from_dict({(0,0)+m:c for m,c in g.to_dict().items()});q=q//gp;return q/q.leading_coefficient()
polys=[fmpq_mpoly(s,ctx)for s in D['quadrics']];polys.sort(key=len);basis=[polys[0],polys[1]]
def vector(q):
 vals=[]
 for c in coefficients(q):vals.append(sum(int(v.numerator)*pow(int(v.denominator),-1,1009)*pow(2,m[2],1009)*pow(3,m[3],1009)*pow(7,m[4],1009)for m,v in c.to_dict().items())%1009)
 return vals
for step in range(5):
 candidates=basis[:];seen={str(q)for q in candidates};A,B=basis;ca,cb=map(coefficients,basis)
 for a,b in zip(ca,cb):
  if not a or not b:continue
  q=primitive(a*B-b*A)
  if q and str(q)not in seen:candidates.append(q);seen.add(str(q))
 candidates.sort(key=lambda q:(len(q),sum(sum(m[2:])for m in q.monoms())))
 chosen=[candidates[0]]
 for q in candidates[1:]:
  if nmod_mat([vector(chosen[0]),vector(q)],1009).rank()==2:chosen.append(q);break
 assert len(chosen)==2
 print('QUAD_BASIS_SIMPLIFY',step,'terms',list(map(len,chosen)),time.monotonic()-st,flush=True)
 if list(map(str,chosen))==list(map(str,basis)):break
 basis=chosen
out={'status':'TWO_SIMPLIFIED_QUADRICS_PROPOSAL_FOR_EXACT_ORIGINAL_REPLAY','free_parameters':['hh','y','t'],'coordinate_variables':['v4','v5'],'quadrics':list(map(str,basis)),'seconds':time.monotonic()-st};Path('work/3508_two_simplified_quadrics.json').write_text(json.dumps(out,indent=2)+'\n')
for i,q in enumerate(basis):print('FINAL_QUAD',i,q,flush=True)
