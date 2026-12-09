from pathlib import Path
import json,itertools,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5936_five_after_quadric_K_model.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'));sc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5)));V=list(sc.gens());Q=[fmpq_mpoly(p,cx).compose(*(V+[sc.constant(8),sc.constant(9)]))for p in d['quadrics']];Phi=[fmpq_mpoly(p,cx).compose(*(V+[sc.constant(8),sc.constant(9)]))for p in d['Phi33']];prime=1009;out=[]
for deg in[4,5,6,7]:
 mons=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),deg)});where={e:i for i,e in enumerate(mons)}
 def monomials(dd):return[math.prod((V[j]for j in w),start=sc.constant(1))for w in itertools.combinations_with_replacement(range(5),dd)]
 src=[q*m for q in Q for m in monomials(deg-2)]+[p*m for p in Phi for m in monomials(deg-4)]
 def vec(p):
  v=[0]*len(mons)
  for ex,c in p.to_dict().items():v[where[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 vv=[vec(p)for p in src];rank=nmod_mat(vv,prime).rank();bd=[j for j,e in enumerate(mons)if e[4]==0];br=nmod_mat([[row[j]for j in bd]for row in vv],prime).rank();row={'degree':deg,'rows':len(mons),'source_count':len(src),'rank':rank,'HF':len(mons)-rank,'V4_zero_boundary_rows':len(bd),'boundary_rank':br,'boundary_HF':len(bd)-br};out.append(row);print(row,flush=True)
Path('work/5937_five_higher_Macaulay_GF_profile.json').write_text(json.dumps({'status':'GF_POINT_ONLY_NO_GENERIC_UPPER_BOUND_UNTIL_POLYNOMIAL_MODEL_SOURCE_BOUND','records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
