"""Finite exact coefficient-space test P*linear in actual Schur Pf span."""
import argparse,itertools,json,time
from flint import nmod_mpoly,nmod_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT

def run(rv=2,sv=4,weight_degree=0,P_power=1):
 st=time.monotonic();tag=f'r{rv}_s{sv}';d=json.load(open(ROOT/f'work/plus_i_after_threeL_recognition_{tag}.json'));p=d['p'];C=nmod_mpoly_ctx.get(names=('x0','x1','x2','x3'),modulus=p);xs=C.gens();P=nmod_mpoly(d['actual_mainP'],C);F=[nmod_mpoly(f,C)for f in d['actual_fifteen_Schur8Pf']];T=[P**P_power]+[P**P_power*x for x in xs];originalF=F;wm=[C.constant(1)]
 for degree in range(1,weight_degree+1):
  for ids in itertools.combinations_with_replacement(range(4),degree):
   term=C.constant(1)
   for j in ids:term*=xs[j]
   wm.append(term)
 F=[f*w for f in F for w in wm];ns=len(F);assert(ns+5)*len(set(m for f in F+T for m in f.to_dict()))<=2000000;mon=sorted(set(m for f in F+T for m in f.to_dict()));cols=[f.to_dict()for f in F]+[{m:-v%p for m,v in f.to_dict().items()}for f in T];A=nmod_mat([[col.get(m,0)for col in cols]for m in mon],p);R,rk=A.rref();piv=[next(j for j in range(ns+5)if R[i,j])for i in range(rk)];relations=[]
 for free in range(ns+5):
  if free in piv:continue
  v=[0]*(ns+5);v[free]=1
  for i,j in enumerate(piv):v[j]=-int(R[i,free])%p
  if any(v[ns:]):relations.append({'linear_coefficients_constant_x0_x1_x2_x3':v[ns:],'positive_Pf_weights':v[:ns]})
 print('FINITE_P_LINEAR_SCHUR_SPAN',tag,'source_rank',nmod_mat([[col.get(m,0)for col in cols[:ns]]for m in mon],p).rank(),'augmented_rank',rk,'weightdegree',weight_degree,'Ppower',P_power,'relations',[(x['linear_coefficients_constant_x0_x1_x2_x3'],sum(v!=0 for v in x['positive_Pf_weights']))for x in relations],'seconds',time.monotonic()-st,flush=True);out={'status':'FINITE_ONLY_POSITIVE_LINEAR_TARGET_GUIDE','point':[rv,sv],'p':p,'relations':relations,'seconds':time.monotonic()-st};(ROOT/f'work/plus_i_after_threeL_P_linear_span_P{P_power}_w{weight_degree}_{tag}.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--r',type=int,default=2);ap.add_argument('--s',type=int,default=4);ap.add_argument('--weight-degree',type=int,default=0);ap.add_argument('--P-power',type=int,default=1);a=ap.parse_args();run(a.r,a.s,a.weight_degree,a.P_power)
