"""Exclude all coefficients of the marked tangent smooth-conic projection I1."""
from pathlib import Path
from itertools import combinations
import hashlib,json,sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_conic_inside_excluded'

def main():
 source=json.loads((ROOT/'certificates/scalar_quarter_two_commutators_conic_reduction_certificate.json').read_text());r=next(v for v in source['all_four_conic_projection_kernels'] if v['case']=='inside_rank1');B0=s.Matrix([[s.sympify(v) for v in row] for row in r['coefficient_matrix']]);ts=s.symbols('t:7');a,b,c,d=Y
 A,B,C,T,u,w=s.symbols('A B C T u w');images=[A*a,B*b+T*c+u*a,C*c,B**2/C*d-2*B*T/C*b-T*T/C*c+w*a];G=s.Matrix(images).jacobian(Y).T;assert s.factor(G.det())==A*B**3
 Q=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])));QQ=s.kronecker_product(G,G)*Q;piv=Q.T.rref()[1];L=(Q[list(piv),:].inv()*QQ[list(piv),:]).applyfunc(s.factor);assert (QQ-Q*L).applyfunc(s.expand)==s.zeros(16,4)
 r0,r1,r2=s.symbols('r0 r1 r2');SS=s.zeros(4)
 for j,t in enumerate([r0,r1,r2]):SS[j,3]=t;SS[3,j]=-t
 SP=L*SS*L.T;actual=SP[:3,3];expected=B**2*s.Matrix([A*A*r0+A*u*r1,A*B*r1,A*T*r1+A*C*r2]);assert (actual-expected).applyfunc(s.expand)==s.zeros(3,1)
 assert B0[3,:].subs({ts[4]:0,ts[5]:0,ts[6]:0})==s.zeros(1,10)
 charts=[('middle',(0,-s.Rational(1,2),0)),('first',(s.Rational(1,2),0,0)),('first_last',(s.Rational(1,2),0,-s.Rational(1,4))),('last',(0,0,-s.Rational(1,4)))]
 reports=[];last=None
 for name,rv in charts:
  sub=dict(zip([ts[4],ts[6],ts[5]],rv));F=B0.subs(sub);pp=[s.factor(pf(F.extract(I,I))) for I in combinations(range(10),8)];gb=s.groebner([p for p in pp if p],*ts[:4],extension=s.I)
  if name=='middle':
   assert list(gb)==[ts[0],ts[1],ts[2]-2*s.I*ts[3]]
   assert F.subs({ts[0]:0,ts[1]:0,ts[2]:2*s.I*ts[3]})[0,:].applyfunc(s.expand)==s.zeros(1,10)
  elif name=='first':assert not list(gb) and F[:,3]==s.eye(10)[:,0]
  elif name=='first_last':assert list(gb)==[1]
  else:assert not list(gb);last=F
  reports.append({'chart':name,'fixed_t4_t6_t5':list(map(str,rv)),'pf8_groebner':list(map(str,gb))})
 data_path=ROOT/'research_inputs/scalar_quarter_conic_inside_syzygies.json';data=json.loads(data_path.read_text());I=data['unit_pivot'];p=s.factor(pf(last.extract(I,I)));assert p==-s.I/2
 Z=s.Matrix.hstack(Q,*K);R=(Z*last[:,I]).applyfunc(s.expand);M=s.kronecker_product(R,s.eye(4)).row_join(s.kronecker_product(s.eye(4),R));N=s.Matrix([[s.sympify(v) for v in row] for row in data['nullspace']]);assert N.shape==(5,48)
 assert (M*N.T).applyfunc(s.expand)==s.zeros(64,5)
 # These are polynomial identities over QQ(i); a nonzero constant specialization proves generic independence.
 for v in N:assert not s.denom(v).free_symbols
 sample=N.subs(dict(zip(ts[:4],[1,2,3,4])));piv=sample.rref()[1];minor=s.factor(sample[:,piv].det());assert minor!=0
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'All scalar +/-i c=2 coefficients with U=<a^2,ab,ac,b^2+cd> excluded.',
 'normalizing_generator_images':list(map(str,images)),'generator_determinant':str(s.factor(G.det())),'cross_SS_action':list(map(str,expected)),
 'all_four_nonzero_cross_SS_charts':reports,'last_chart_constant_six_pivot':I,'pivot_pfaffian':str(p),
 'last_chart_cubic_relation_shape':[64,48],'five_polynomial_syzygies_identity_verified':True,'syzygy_independence_sample':[1,2,3,4], 'independence_minor_columns':list(piv),'independence_minor':str(minor),
 'polynomial_syzygy_data':'research_inputs/scalar_quarter_conic_inside_syzygies.json','data_sha256':hashlib.sha256(data_path.read_bytes()).hexdigest(),
 'uniform_conclusion':'The last chart has a polynomial six-relation basis at every parameter; five generically independent polynomial syzygies force every44minor to vanish identically, hence dim A3>=21 at every specialization.',
 'limitations':['Outside conic O0, all line-containing projections, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all four intrinsic cross-SS orbits, universal zero-row/square/rank8 exclusions, polynomial six-relation basis and five cubic syzygies excluding all final-chart parameters')
if __name__=='__main__':main()
