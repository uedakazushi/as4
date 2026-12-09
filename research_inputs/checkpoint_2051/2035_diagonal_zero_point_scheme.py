import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from itertools import combinations
r=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}).subs(u,1) for co in row] for row in r['kernel']]);a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,2*a*c-b*d,c*d]);val={0:1,1:1,2:2,5:1,6:-s.Rational(13,11),10:1,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);p=s.symbols('x0:4');M=s.Matrix([[sum(R[4*i+j,k]*p[j] for j in range(4)) for k in range(6)] for i in range(4)]);equations=[s.expand(M[:,ii].det()) for ii in combinations(range(6),4)];axis=int(sys.argv[1]);vars=[q for j,q in enumerate(p) if j!=axis];polys=[s.expand(eq.subs(p[axis],1)) for eq in equations];G=s.groebner(polys,*vars,domain=s.QQ_I);print('D0_POINT_GB',axis,len(G.polys),flush=True)
for poly in G:print(s.factor(poly,extension=s.I),flush=True)
Path(f'work/2035_diagonal_zero_point_scheme_chart{axis}.json').write_text(json.dumps({'axis':axis,'GB':list(map(str,G))},indent=2)+'\n')
