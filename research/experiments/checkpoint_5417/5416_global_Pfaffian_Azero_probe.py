from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=json.load(open('work/5415_global_Pfaffian_norm_probe.json'));c=fmpq_mpoly_ctx.get(('z','c','Iu','J','u','v'));z,cc,Iu,J,u,v=c.gens();zero=c.constant(0);P=fmpq_mpoly(s['P_in_D_invariants'],c);vv=(4*u+1)/3
B=8*u*u-10*u*v+3*v*v+6*u-4*v+1;N=16*u*u-10*u*v+v*v+6*u-1;T=8*u*u-8*u*v+v*v+40*u-6*v+1;b=12*u*u-16*u*v+3*v*v+24*u-10*v-1
Cs=-N.compose(z,cc,Iu,J,u,vv)*Iu*J/8;Zs=T.compose(z,cc,Iu,J,u,vv)*J*J/8
poly=P.compose(Zs,Cs,Iu,J,u,vv);hi=int(max(ex[2]for ex in poly.monoms()));hj=int(max(ex[3]for ex in poly.monoms()));num=zero
for ex,co in poly.to_dict().items():assert ex[0]==ex[1]==ex[5]==0;num+=co*u**int(ex[4]+hi-ex[2])*(u-1)**int(hj-ex[3])
print('FINITE_A0_P_NUM',num.factor(),'DENPOWERS',hi,hj,flush=True)
Path('work/5416_global_Pfaffian_Azero_probe.json').write_text(json.dumps({'u_denominator_power':hi,'u_minus1_denominator_power':hj,'numerator':str(num),'factorization':str(num.factor())},indent=2)+'\n')
