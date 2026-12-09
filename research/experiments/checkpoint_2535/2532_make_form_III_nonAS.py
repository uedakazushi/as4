from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_mixed_correction_nonAS_family';vp=['(3*q**2+1)/(2*q**2)','(-q**2-2*q+1)/(2*q)','-1','1/q','(-3*q**2+2*q-1)/(4*q)','2-q','(q**2+1)**2/(4*q)','(-q**2+2*q+1)/2','(-3*q**2+2*q-1)/(2*q)','(q**2+1)/2','1','0'];dep='certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json';ip=Path('research_inputs')/(slug+'.json');ip.write_text(json.dumps({'scope':'Literal rational rank6 formIII family, not ambientcandidateclassification','v':vp,'P':'-(q-1)**4*(q+1)/(2*q**2)','expected_generic_H':[1,4,10,20,35,56,88],'dependency':dep,'dependency_sha256':hashlib.sha256(Path(dep).read_bytes()).hexdigest()},indent=2)+'\n')
prefix=Path('work/2521_form_III_rational_family_PBW_probe.py').read_text().split('for permutation in')[0];prefix=prefix.replace("import sys,json,itertools,time","import sys,json,itertools,time,hashlib");prefix=prefix.replace("sys.path.insert(0,'code')","sys.path.insert(0,str(Path(__file__).resolve().parent))");prefix=prefix.replace('start=time.monotonic();q=',"ROOT=Path(__file__).resolve().parents[1];SLUG='"+slug+"';literal_path=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(literal_path.read_bytes());assert hashlib.sha256((ROOT/literal['dependency']).read_bytes()).hexdigest()==literal['dependency_sha256'];start=time.monotonic();q=");prefix=prefix.replace("Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json')","(ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json')")
a=prefix.index('v=s.Matrix([');b=prefix.index(';C=s.zeros',a);prefix=prefix[:a]+"v=s.Matrix([s.sympify(c,locals={'q':q})for c in literal['v']])"+prefix[b:]
extra=r'''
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
'''
Path('code/verify_'+slug+'.py').write_text('"""All-closed non-AS proof for an explicit formIII rank-six family."""\n'+prefix+extra)
