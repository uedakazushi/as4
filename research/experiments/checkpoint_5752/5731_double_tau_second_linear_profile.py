from pathlib import Path
import sys,json,time,itertools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();d=json.load(open('work/5722_double_tau_linear_RR.json'));m=build_double_cubic_point_model('.');cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7)));W=cx.gens();z=cx.constant(0);old=m['tc'];prime=1009;mons=sorted({tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)});wh={ex:i for i,ex in enumerate(mons)};ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];report=[]
for at in [1,2,3,5,9,11]:
 def ev(cs):return sum((fmpq(v)*at**j for j,v in enumerate(cs)),fmpq(0))
 L=[[ev(c['n'])/ev(c['d'])for c in row]for row in d['linear_forms']];images=[-sum((L[i][j]*W[j-5]for j in range(5,12)),z)for i in range(5)]+list(W)
 def res(q):
  out=z
  for ex,c in q.to_dict().items():
   term=cx.constant(c*at**int(ex[12]))
   for v,e in zip(images,ex[:12]):
    if e:term*=v**int(e)
   out+=term
  return out
 qs=[res(q)for q in m['normalized_Q']];ps=[res(m['normalized_sources'][1170+i])for i in ixs];P=res(m['normalized_P']);sources=[q*W[i]*W[j]for q in qs for i in range(7)for j in range(i,7)]+ps;targets=[P*w for w in W]
 def vec(p):
  row=[0]*len(mons)
  for ex,c in p.to_dict().items():row[wh[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return row
 A=nmod_mat([vec(p)for p in sources],prime);B=nmod_mat([vec(p)for p in targets],prime);R,r=A.rref();piv=[next(j for j in range(len(mons))if R[i,j])for i in range(r)];BC=nmod_mat([[B[i,j]for j in piv]for i in range(7)],prime);RT=nmod_mat([[R[i,j]for j in range(len(mons))]for i in range(r)],prime);E=B-BC*RT;count=7-E.rank();out={'tau':at,'prime':prime,'matrix_shape':[len(sources),len(mons)],'source_rank':r,'extra_linear_necessities':count,'seconds':time.monotonic()-st};print('SECOND_LINEAR_PROFILE',out,flush=True);report.append(out)
Path('work/5731_double_tau_second_linear_profile.json').write_text(json.dumps({'status':'FINITE_FIELD_DISCOVERY_ONLY_NOT_PROOF','profiles':report},indent=2)+'\n')
