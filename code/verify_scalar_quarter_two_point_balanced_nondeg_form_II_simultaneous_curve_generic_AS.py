"""Original rational simultaneous-correction family and finite premises for generic AS4.

The all-degree Koszul conclusion uses the written finite-flat-dual/bar-complex
specialization argument. No common closed Koszul open or all-fiber AS claim.
"""
import hashlib,itertools,json,sys,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','proved_family_input','proved_uniform_AS_input']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
x=s.Symbol('x',real=True);y=(x*x-1)/4;u=s.Matrix([s.sympify(co,locals={'x':x})for co in literal['u']]);assert u[11]==1
p,q,v,w=s.symbols('x y u w',real=True);params=[p,q,v,w];ch=next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(t):t for t in params}).subs({p:x,q:y,v:1,w:0})for co in row]for row in ch['polynomial_kernel']]);C=s.zeros(12)
for co,(i,j)in zip(N*u,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
K=s.QQ_I.frac_field(x);CC=DM.from_Matrix(C).convert_to(K);data=CC.to_list()
@lru_cache(None)
def pf(indices):
 if not indices:return K.one
 return sum(((-1 if j%2==0 else 1)*data[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),K.zero)
P=pf(tuple(range(6)));expected=(x**3-3*x*x-x-5)*(x**3+x*x-x-9)**4/(32*(x-1)**5*(x+1)**6);assert P==K.from_sympy(expected)
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
A=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*A.inv();assert(CC-graph*A*graph.transpose()).is_zero_matrix
a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(t)for t in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+x*a*a+y*a*c]],*[s.I*t for t in WEDGES])).convert_to(K);relations=frame*graph;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256))
D=s.Poly((x*x-1)*(x**3-3*x*x-x-5)*(x**3+x*x-x-9),x,domain=s.QQ_I);assert D.eval(0)!=0
for row in [[K.from_sympy(co)for co in u]]+relations.to_list():
 for co in row:
  denominator=s.Poly(co.denom.as_expr(),x,domain=s.QQ_I)
  while denominator.degree()>0:
   common=denominator.gcd(D);assert common.degree()>0;denominator=denominator.exquo(common)
family=json.loads((ROOT/literal['proved_family_input']).read_text());r=s.Symbol('r',real=True);closed=s.Matrix([s.cancel(s.sympify(co,locals={'r':r}).subs(r,-1))for co in family['u']]);assert u.subs(x,0)==closed;assert y.subs(x,0)==-s.Rational(1,4);assert P==K.from_sympy(expected)and K.to_sympy(P).subs(x,0)!=0
zeta=s.Symbol('zeta');diff=s.together(y.subs(x,zeta*zeta*x)-zeta*y);assert s.expand(s.rem(s.Poly(4*diff,zeta),s.Poly(zeta**3-1,zeta)).as_expr()-(zeta-1))==0
report={
 'status':'PASS_ORIGINAL_SIMULTANEOUS_CURVE_GENERIC_AS_FINITE_PREMISES',
 'scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'projection':'Q=b²+bc+x a²+(x²-1)ac/4','compact_u':literal['u'],
 'original_P':str(s.factor(expected)),'original_border_Pfaffians_verified':15,'original_cyclic_coefficients_verified':256,
 'all_closed_candidate_open':'(x²-1)*(x³-3x²-x-5)*(x³+x²-x-9)!=0','actual_relation_basis_regular_on_declared_open':True,
 'proved_AS_closed_alignment':'All12 original compact coordinates at x0 exactly B_r=-1; same projection and original frame imply same C/R/W. The pinned uniform-AS family theorem supplies Koszul AS4 and finite actual dual146410.',
 'geometric_generic_AS_reason':'Written finite-flat-dual open through the known AS fiber; each internally graded finite bar complex has generic ranks at least the exact special ranks, hence all off-diagonal generic homology vanishes.',
 'conditional_AS_member_isomorphisms':'F_x~F_xprime iff xprime=x; Aut_gr=Gm. For x!=0 such AS members are disjoint from the previously classified single-correction axes by projection orbits.',
 'normalizer_curve_identity':'4*(y(zeta²x)-zeta*y(x)) modulo zeta³-1 equals zeta-1, so any projection orbit meeting this curve twice has zeta=1.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['All closed AS regularity away from the proved x0 fiber is unresolved by this verifier.','No full simultaneous-parameter candidate coverage or global classification.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_ORIGINAL_SIMULTANEOUS_CURVE_GENERIC_AS_FINITE_PREMISES',time.monotonic()-start,flush=True)
