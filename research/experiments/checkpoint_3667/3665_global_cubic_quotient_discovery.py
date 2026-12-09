from pathlib import Path
import json
from flint import fmpq_mpoly_ctx
c=fmpq_mpoly_ctx.get(('H','k','X','Y','Z','u','v','d'),ordering='lex');H,k,X,Y,Z,u,v,d=c.gens();one=c.constant(1);defs=[H+1/H if False else H*H+2*H+1,-k*k*H,k*(H+1)]
# Clear the only Laurent denominator H: X=(H+1)^2/H.
assert (H+1)**2*(-k*k*H)+H*(k*(H+1))**2==0
UU=1+Z-Y;VV=X-2+3*Z-6*Y-Y*Z;C=d**3+(6-2*u)*d*d+(u*u-11*u+12+v)*d+6*u*u-14*u+8+v-u*v
assert C.compose(H,k,X,Y,Z,UU,VV,Z)==X*Y+Z*Z
XX=v-6*u+8-u*d+4*d+d*d;YY=d+1-u
assert 1+d-YY==u and XX-2+3*d-6*YY-YY*d==v
assert C==XX*YY+d*d
A=6-2*u;B=u*u-11*u+12+v;D=6*u*u-14*u+8+v-u*v;disc=A*A*B*B-4*B**3-4*A**3*D-27*D*D+18*A*B*D
assert disc==(v*v-4*u**3)*(u*u+18*u-4*v-27)
assert C.compose(H,k,X,Y,Z,one,-2*one,d)==d*d*(d+4)
assert C.compose(H,k,X,Y,Z,9*one,54*one,d)==(d-4)**3
print('GLOBAL_QUADRIC_CONE_CUBIC_MODEL_IDENTITIES_PASS',flush=True)
Path('work/3665_global_cubic_quotient_discovery.json').write_text(json.dumps({'ring':'K[X,Y,Z,w]/(X*Y+Z^2)','map_to_projection':{'u':'1+Z-Y','v':'X-2+3*Z-6*Y-Y*Z','w':'w'},'inverse_from_cubic':{'X':'v-6*u+8-u*d+4*d+d^2','Y':'d+1-u','Z':'d'},'singular_line':'X=Y=Z=0 -> u=1,v=-2,d=0','status':'EXACT_QQ_IDENTITIES_PENDING_PROOF'},indent=2)+'\n')
