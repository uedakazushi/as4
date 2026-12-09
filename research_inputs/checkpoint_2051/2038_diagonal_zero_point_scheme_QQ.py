import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from itertools import combinations
r=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}).subs(u,1) for co in row] for row in r['kernel']]);a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,2*a*c-b*d,c*d]);val={0:1,1:1,2:2,5:1,6:-s.Rational(13,11),10:1,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);p=s.symbols('x0:4');M=s.Matrix([[sum(R[4*i+j,k]*p[j] for j in range(4)) for k in range(6)] for i in range(4)]);equations=[s.expand(M[:,ii].det()) for ii in combinations(range(6),4)];axis=int(sys.argv[1]);vars=[q for j,q in enumerate(p) if j!=axis];polys=[s.expand(eq.subs(p[axis],1)) for eq in equations];
from scalar_quarter_nonreduced_211_cas import replay
import math
polys=[s.expand(pp.subs(s.I,s.Symbol('i'))) for pp in polys];ii=s.Symbol('i')
def fmt(pp):
 den=s.ilcm(*[s.denom(co) for co in s.Poly(pp,*vars,ii).coeffs()]);return s.sstr(s.expand(den*pp)).replace('**','^')
script='ring scalarQuarterRing=(0,i),('+','.join(map(str,vars))+'),dp;minpoly=i^2+1;\nideal I='+','.join(map(fmt,polys))+';\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int k=1;k<=ncols(RI);k++){if(RI[k]!=0){ERROR("Originalpoint");}}print("GB_BEGIN");print(G);print("GB_END");print("POINT_SCHEME_QQ_DISCOVERY_PASS");quit;\n'
try:
 r=replay(script,'point_scheme_QQ','scalar_quarter_Kronecker_samples_discovery','POINT_SCHEME_QQ_DISCOVERY_PASS',timeout=40,return_stdout=True);out=r.pop('stdout');r['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0];print(r['GB'],flush=True)
except Exception as error:r={'unresolved':str(error)};print(r,flush=True)
Path('work/2038_diagonal_zero_point_scheme_QQ.json').write_text(json.dumps(r,indent=2)+'\n')
