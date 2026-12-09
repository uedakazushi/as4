from pathlib import Path
import json,functools
from flint import nmod_poly
D=json.loads(Path('work/3957_Pzero_M4_data.json').read_text());p=D['prime'];vals=[int(s)for s in Path('work/3965_trace_probe.txt').read_text().splitlines()];assert len(vals)==54;F=nmod_poly(vals[:6]+[1],p);A=[nmod_poly(vals[6+6*j:12+6*j],p)for j in range(8)];assert F.gcd(F.derivative()).degree()==0
@functools.cache
def mon(e):
 z=nmod_poly([1],p)
 for a,n in zip(A,e):z=(z*(a**n))%F
 return z
for j,poly in enumerate(D['polynomials']):
 z=nmod_poly([],p)
 for ex,pa,num,den in poly:
  c=int(num)*pow(int(den),-1,p)%p
  for k in range(3):c=c*pow(D['point'][k],pa[k],p)%p
  z=(z+c*mon(tuple(ex[:8])))%F
 assert not z,j
h=nmod_poly([0,1],p);assert not (2*A[3]*h+A[2]-3*A[3]+14*A[4]-2*A[5])%F
print('GF_REDUCED_SEXTIC_SQUAREFREE_ALL49_SOURCE_IDENTITIES_H_RECOVERY_PASS',F,flush=True);Path('work/3965_trace_probe_verified.txt').write_text('PASS_GF_ONLY: 54 trace coefficients; squarefree sextic, all49 original equations and h recovery modulo sextic. No characteristic-zero assertion.\n')
