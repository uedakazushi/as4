"""Finite Fp[r,s] MODULE guide, no parameter fractionfield inversions.
Sourcephase4 preserved;positiveweight candidate requiresnativecharzero replay.
"""
import json
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

def run():
 source=json.load(open(ROOT/'work/global_real_Q_weighted_r_actual_source.json'));p=1009;C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();D=r*r*s-1;R3=D+4;L=(r*r-1)*(r*r*s*s-1);U=r*s*(s-1)*(s+1)*D*R3;H=s*s-98*s+1;Q=s*s+6*s+1;factor=L*U*H*Q
 def scalar(c):q=fmpq(c);assert int(q.denominator)%p;return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
 def poly(co):
  terms=[]
  for a,b,c in co:
   v=scalar(c)
   if v:terms.append(str(v)+(f'*r^{a}'if a else'')+(f'*s^{b}'if b else''))
  return'+'.join(terms)or'0'
 def vector(row):
  dd={m:poly(co)for m,co in row};return'['+','.join(dd.get(m,'0')for m in range(70))+']'
 targets=[]
 for row in source['actual_targets_P_ell_m']:
  targets.append([[m,[[a,b,str(c)]for(a,b),c in(C.from_dict({(a,b):fmpq(c)for a,b,c in co})*factor).to_dict().items()]]for m,co in row])
 out='ring R=1009,(r,s),dp;\noption(redSB);\nmodule M='+','.join(vector(row)for row in source['actual_columns'])+';\nmodule T='+','.join(vector(row)for row in targets)+';\nint t=timer;\nmodule B=std(M);\nprint("FINITE_PARAMETER_MODULE_BASIS");\nprint(size(B));\nprint(timer-t);\nmodule rem=reduce(T,B);\nprint("FINITE_TARGET_REMAINDERS");\nprint(rem);\nif(rem==0){matrix W=lift(M,T);write("work/global_real_Q_parameter_module_finite_weights.txt",W);print("FINITE_PARAMETER_MODULE_LIFT_WRITTEN");}\nquit;\n';path=ROOT/'work/global_real_Q_parameter_module_finite.sing';path.write_text(out);print('FINITE_PARAMETER_MODULE_INPUT',path,len(out),'factor',factor,flush=True)
if __name__=='__main__':run()
