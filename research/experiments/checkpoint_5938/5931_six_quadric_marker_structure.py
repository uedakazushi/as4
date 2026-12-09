from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5906_conditional_six_free_model.json'));l=json.load(open('work/5907_six_free_marker_tests.json'));cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));sc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6)));V=sc.gens();ss=list(V)+[sc.constant(8),sc.constant(9)];Q=[fmpq_mpoly(p,cx).compose(*ss)for p in d['quadrics']];Phi=[fmpq_mpoly(p,cx).compose(*ss)for p in d['Phi33']];P=fmpq_mpoly(d['P'],cx).compose(*ss);L=[fmpq_mpoly(p,cx).compose(*ss)for p in l['marker_linears']];mons=sorted({tuple(w.count(i)for i in range(6))for w in itertools.combinations_with_replacement(range(6),4)});where={e:i for i,e in enumerate(mons)};prime=1009

def vec(p):
 v=[0]*len(mons)
 for ex,c in p.to_dict().items():v[where[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
 return v
sources=[q*V[i]*V[j]for q in Q for i in range(6)for j in range(i,6)];r=nmod_mat([vec(p)for p in sources],prime).rank();r2=nmod_mat([vec(p)for p in sources]+[vec(P*ll)for ll in L],prime).rank();print('SIX_QUAD_ONLY_PMARKER_GF_RANK',r,'AUG',r2,flush=True)
text='ring R=1009,(zz,'+','.join('v'+str(i)for i in range(6))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in Q)+';\npoly P='+str(P)+';\nideal J=I,1-zz*P;\nideal G=slimgb(J);\nprint("QUAD_ONLY_PUNIT");size(G);dim(G);G;\nquit;\n';Path('work/5931_six_Q_only_GF.sing').write_text(text)
Path('work/5931_six_Q_marker_GF_profile.json').write_text(json.dumps({'status':'GF_POINT_ONLY_NOT_GENERIC_PROOF','source_rank':r,'augmented_rank':r2,'source_Q_count':15,'point':[8,9],'seconds':time.monotonic()-st},indent=2)+'\n')
