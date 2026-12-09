"""All-closed non-AS proof for an explicit formIII rank-six family."""
"""Original rational formIII family: exact PBW-order search, no ambient-necessity claim."""
import sys,json,itertools,time,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_mixed_correction_nonAS_family';literal_path=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(literal_path.read_bytes());assert hashlib.sha256((ROOT/literal['dependency']).read_bytes()).hexdigest()==literal['dependency_sha256'];start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads((ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:q,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([s.sympify(c,locals={'q':q})for c in literal['v']]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix
a,b,c,dd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(z)for z in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+q*a*c]],*[s.I*z for z in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));cases=[]

from functools import lru_cache
values=CC.to_list()
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*values[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));expectedP=K.from_sympy(s.sympify(literal['P'],locals={'q':q}));assert P==expectedP
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
# The actual six relation columns are regular on q*(q²-1)!=0.
D=s.Poly(q*(q*q-1),q,domain=s.QQ_I);denominators=set()
for row in relations.to_list():
 for co in row:
  poly=s.Poly(co.denom.as_expr(),q,domain=s.QQ_I);denominators.add(str(poly.as_expr()))
  while poly.degree()>0:
   common=s.gcd(poly,D);assert common.degree()>0,('UnexpectedOriginalRelationPole',poly.as_expr());poly=poly.exquo(common)
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
base=GaussianMultivariateFunctionField(q);raw=relations.to_list();primal=[[(i,j,base.from_fraction_field(K,raw[4*i+j][col]))for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)];H,steps=hilbert(primal,base,6);assert H==literal['expected_generic_H']and H[6]>84
report={'status':'PASS_ENTIRE_RATIONAL_FAMILY_NONAS','scope':'For every closed lambda!=0,+1,-1, this explicit rank6 scalarcyclic formIII family is NOT AS4. Ambient formIII candidatecoverage and other components remain open.','input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'uniform_kernel_dependency_sha256':literal['dependency_sha256'],'v':literal['v'],'original_P':str(s.factor(P.as_expr())),'original_border_Pfaffians_zero':15,'original_scalar_cyclic_coefficients':256,'actual_relation_denominators':sorted(denominators),'generic_H_through6':H,'exact_generic_quotients':steps,'all_closed_degree6_lower_bound':88,'all_closed_argument':'Original six relation columns form a regular rank6 basis over QQ(i)[q,1/(q(q²-1))]. Full fixed-degree6 tensor Macaulay matrix7680x4096 has generic rank4008 (exact recursive quotient). Therefore all4009minors vanish identically and every closed fiber has rank<=4008, hence dimA6>=88>84. No specialization lower bound in wrong direction.','both_scalar_Nakayama_signs':'By Gaussian conjugation','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No assertion that this family exhausts the formIII candidate locus.','No formIII or global AS classification completion.','lambda0,+1,-1 are outside this rational P-unit family.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS_ALL_CLOSED_RATIONAL_FORM_III_FAMILY_NONAS_H6_AT_LEAST88',time.monotonic()-start,flush=True)
