import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_multivariate_hilbert import hilbert
a,b,c,d=Y;data=reconstruct([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*d+a*a]);v=data['symbols'];z,t=s.symbols('z t',real=True)
for alpha,beta in product([1,-1],repeat=2):
 vals={8:1,4:alpha*2*s.I,1:1+alpha*s.I,9:z,7:z,6:-z,3:-2*z,11:t,0:2*t+beta*2*s.I*z};C=s.zeros(12)
 for co,(j,k) in zip(data['kernel']*s.Matrix([vals.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
 print('BRANCH',alpha,beta,'PS',s.factor(data['SS_Pfaffian'].subs(dict(zip(v,[vals.get(j,0) for j in range(12)])),simultaneous=True)),flush=True);B=(C[6:,:6]*C[:6,:6].inv(method='DM')).applyfunc(s.cancel)
 for sign in [1,-1]:
  u=s.zeros(6,1);u[0]=sign*2*s.I;u[2]=-1;print('ACTUAL_SQUARE',sign,all(s.cancel(co)==0 for co in B*u),flush=True)
 R=(data['frame']*C[:,:6]*C[:6,:6].inv()).subs({z:1,t:0}).applyfunc(s.expand);K=s.QQ_I;rels=[[(j,k,K.from_sympy(s.expand(R[4*j+k,col]))) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0] for col in range(6)];H,_=hilbert(rels,K,5);print('H_SAMPLE',H,flush=True)
