import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
from flint import nmod_poly
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
u=s.Symbol('u');v=s.symbols('v:15');rec=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());D=build_model(False,'simple3_lambda3');loc={'u':u};su={v[int(q[1:])]:s.cancel(s.sympify(text,locals=loc).subs(u,1))for q,text in rec['values'].items()};C=D['matrix'].subs(su,simultaneous=True);Wexact=(D['frame']*C*D['frame'].T).applyfunc(s.expand);x=s.symbols('x1 x2 x3');loc=dict(zip(map(str,x),x));gb=[s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc)for line in Path('work/1501_lambda3_onezero_corner_points0.out').read_text().splitlines()if line.startswith('G[')];G1=s.Poly(gb[0],x[2],domain=s.QQ)
for prime in s.primerange(101,10000):
 if prime%4!=1 or 9000*4950000*250000%prime==0:continue
 pp=nmod_poly([int(q)%prime for q in reversed(G1.all_coeffs())],prime);fac=pp.factor()[1]
 if all(p.degree()==1 for p,e in fac):break
else:raise RuntimeError('No split prime')
ii=next(j for j in range(2,prime)if j*j%prime==prime-1);roots=[(-int(p[0])*pow(int(p[1]),-1,prime))%prime for p,e in fac];points=[]
for root in roots:
 if not root:points.append([1,0,0,0]);continue
 b=s.Poly(gb[1].subs(x[2],root),x[1],domain=s.QQ);x2=(-int(b.coeff_monomial(1))*pow(int(b.coeff_monomial(x[1])), -1,prime))%prime;c=s.Poly(gb[3].subs({x[2]:root,x[1]:x2}),x[0],domain=s.QQ);x1=(-int(c.coeff_monomial(1))*pow(int(c.coeff_monomial(x[0])),-1,prime))%prime;point=[1,x1,x2,root];assert all(int(q.subs(dict(zip(x,point[1:]))))%prime==0 for q in gb);points.append(point)
points.extend([[0,1,0,0],[0,0,1,0]])
# An arbitrary fourth coordinate vector may be used only for a final full-space edge.
points.append([0,0,0,1]);K=s.GF(prime)
def gf(c):
 a,b=s.expand(c).as_real_imag();return(int(a.p)*pow(int(a.q)%prime,-1,prime)+ii*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
W=Wexact.applyfunc(gf);print('CORNER_MOD_POINTS',prime,ii,points,flush=True);Path('work/1502_lambda3_corner_modular_points_report.json').write_text(json.dumps({'prime':int(prime),'i':ii,'points':points,'lastpoint_arbitrary_full_extension':True},indent=2)+'\n');pointsrec={'points':points};src=Path('work/1305_lambda3_special_modular_filtration.py').read_text();body=src[src.index('w=list(W);'):];body=body.replace('work/1305_lambda3_special_modular_filtration_report.json','work/1502_lambda3_corner_modular_filtration_report.json');exec(body)
