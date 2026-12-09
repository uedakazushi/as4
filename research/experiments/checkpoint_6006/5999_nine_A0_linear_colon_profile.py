from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();m=json.load(open('work/5889_double_surface_conditional_model.json'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));W=list(wc.gens());pc=fmpq_mpoly_ctx.get(('k','tau'));co=json.load(open('work/5900_conditional_parameter_module.json'))['targets'][0]['linear_coefficients'];records=[]
for k,tau in[(8,9),(27,7),(2,7)]:
 sub=W+[wc.constant(k),wc.constant(tau)];Q=[fmpq_mpoly(p,ctx).compose(*sub)for p in m['quadrics']];aa=[sum(c*k**int(e[0])*tau**int(e[1])for e,c in fmpq_mpoly(p,pc).to_dict().items())for p in co];L=sum((a*w for a,w in zip(aa,W)),wc.constant(0));mon=sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),2)});where={e:i for i,e in enumerate(mon)};prime=1009
 def vec(p):
  out=[0]*45
  for e,c in p.to_dict().items():out[where[e]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return out
 A=[vec(q)for q in Q];B=[vec(L*w)for w in W];N,nn=nmod_mat([[a[i]for a in A]+[-b[i]%prime for b in B]for i in range(45)],prime).nullspace();tail=[[int(N[j,c])for j in range(15,24)]for c in range(nn)];RR,rank=nmod_mat(tail,prime).rref();record={'point':[k,tau],'colon_linear_dimension':rank,'rows':[[int(RR[i,j])for j in range(9)]for i in range(rank)]};records.append(record);print(record,flush=True)
Path('work/5999_nine_A0_linear_colon_profile.json').write_text(json.dumps({'status':'GF_POINT_ONLY_NOT_GENERIC_PROOF','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
