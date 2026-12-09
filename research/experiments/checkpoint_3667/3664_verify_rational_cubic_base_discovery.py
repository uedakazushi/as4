from pathlib import Path
import json
from flint import fmpq_mpoly_ctx
ctx=fmpq_mpoly_ctx.get(('h','x','y','d'),ordering='lex');h,x,y,d=ctx.gens();H=h**3-y*h*h+x*h-1;ih=h*h-y*h+x;aa=x*h;bb=y*ih;dd=(aa+bb-2)%H;u=x*y;v=x**3+y**3;theta=(h**3+ih**3-2)%H;N=d**3+(6-2*u)*d*d+(u*u-11*u+12)*d+6*u*u-14*u+8;Delta=u-d-1
assert (h*ih)%H==1 and (aa*bb-u)%H==0
assert (h**3*(1-bb)-(1-aa))%H==0
assert (N-v*Delta).compose(h,x,y,dd)%H==0
assert (theta-(v-6*u+4-dd*u+4*dd+dd*dd))%H==0
uc=fmpq_mpoly_ctx.get(('u','v'),ordering='lex');uu,vv=uc.gens();A=6-2*uu;B=uu*uu-11*uu+12+vv;C=6*uu*uu-14*uu+8+vv-uu*vv;disc=A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C
assert disc==(vv*vv-4*uu**3)*(uu*uu+18*uu-4*vv-27)
print('ALL_RATIONAL_CUBIC_IDENTITIES_PASS',str(disc),flush=True);Path('work/3664_rational_cubic_discovery.json').write_text(json.dumps({'d':'xh+y/h-2','v_numerator':'d^3+(6-2*u)*d^2+(u^2-11*u+12)*d+6*u^2-14*u+8','v_denominator':'u-d-1','d_cubic':'d^3+(6-2*u)*d^2+(u^2-11*u+12+v)*d+6*u^2-14*u+8+v-u*v','d_cubic_discriminant':'(v^2-4*u^3)*(u^2+18*u-4*v-27)','theta_from_d':'v-6*u+4-u*d+4*d+d^2','status':'EXACT_QQ_IDENTITIES_DISCOVERY_PENDING_PROOF'},indent=2)+'\n')
