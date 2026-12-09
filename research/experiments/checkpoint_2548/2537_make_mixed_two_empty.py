from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_mixed_correction_two_empty';qq=json.loads(gzip.decompress(Path('work/2531_form_III_lambda2_all_QQ_necessities.json.gz').read_bytes()));lift=json.loads(gzip.decompress(Path('work/2536_form_III_lambda2_ideal_membership_lift.json.gz').read_bytes()));dep='certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json';literal={'quadratic_necessities':qq,'cover_ideal_membership':lift,'uniform_kernel_dependency':dep,'uniform_kernel_dependency_sha256':hashlib.sha256(Path(dep).read_bytes()).hexdigest()};ip=Path('research_inputs')/(slug+'.json.gz');ip.write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),9,mtime=0))
setup=Path('work/2531_form_III_lambda2_all_QQ_necessities.py').read_text();setup=setup[setup.index('import sys,'):setup.index('prime=1009')].rstrip().rstrip(';')+'\n';setup=setup.replace('import sys,json,itertools,time,gzip','import sys,json,itertools,time,gzip,hashlib');setup=setup.replace("sys.path.insert(0,'code')","sys.path.insert(0,str(Path(__file__).resolve().parent))");setup=setup.replace('from flint import nmod_mat,fmpq,fmpq_mat','from flint import fmpq,fmpq_mpoly_ctx');setup=setup.replace('start=time.monotonic();d=',"ROOT=Path(__file__).resolve().parents[1];SLUG='"+slug+"';literal_path=ROOT/'research_inputs'/(SLUG+'.json.gz');literal=json.loads(gzip.decompress(literal_path.read_bytes()));assert hashlib.sha256((ROOT/literal['uniform_kernel_dependency']).read_bytes()).hexdigest()==literal['uniform_kernel_dependency_sha256'];start=time.monotonic();d=");setup=setup.replace("Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json')","(ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json')");a=setup.index('relations=[R.from_expr(');b=setup.index(';targets=',a);setup=setup[:a]+"relations=[R.from_expr(s.sympify(text))for text in literal['quadratic_necessities']['relations']]"+setup[b:]
body=r'''
assert N[r['compact_free_rows'],:]==s.eye(12)
witness=literal['quadratic_necessities']['witness'];assert witness['status']=='PASS'and witness['source_count']==len(sources)and len(targets)==66
assert witness['target_hashes']==[polynomial_hash(p)for p in targets]
for j,digest in witness['source_hashes'].items():assert polynomial_hash(sources[int(j)])==digest
ctx=native['context'];nsources=[ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in pp.items()})for pp in sources]
for j,(target,terms)in enumerate(zip(targets,witness['identities'])):
 answer=sum((fmpq(term['coefficient'])*nsources[term['source']]for term in terms),ctx.constant(0));expected=ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in target.items()});assert answer==expected
assert len(witness['identities'])==66
print('PASS_ALL66_ORIGINAL_QQ_NECESSITIES',time.monotonic()-start,flush=True)
# All cover conditions are verified as polynomial ideal identities, without CAS.
ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('h',),ordering='lex');vv=s.symbols('v:12');h=s.Symbol('h');variables=vv+(h,)
def convert(expr):return ctx2.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in s.Poly(s.sympify(expr),*variables,domain=s.QQ).terms()})
PP=ctx2.from_dict(native['SS'].to_dict());border=[ctx2.from_dict(native['pfaffian'](tuple(range(6))+(i,j)).to_dict())for i,j in itertools.combinations(range(6,12),2)];quads=[convert(text)for text in literal['quadratic_necessities']['relations']];ideal_sources=border+quads+[ctx2.gens()[-1]*PP-1];cover=literal['cover_ideal_membership'];assert cover['status']=='PASS_ACTUAL_QQ_IDEAL_MEMBERSHIP'and len(ideal_sources)==cover['source_count']==82
for target,terms in zip(cover['normal_conditions'],cover['identities']):
 answer=sum((ideal_sources[term['source']]*convert(term['coefficient_polynomial'])for term in terms),ctx2.constant(0));assert answer==convert(target)
assert len(cover['identities'])==13
print('PASS_ALL13_FULL_CANDIDATE_COVER_IDEAL_IDENTITIES',time.monotonic()-start,flush=True)
# If v10=0, the quadratic condition gives v11=0, contradicting cubic constant32.
assert s.sympify(cover['normal_conditions'][10]).subs(vv[10],0)==vv[11]**2
assert s.sympify(cover['normal_conditions'][11]).subs({vv[10]:0,vv[11]:0})==32
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
a,b,c,dd=Y;quadrics=[a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+2*a*c];check=reconstruct_unit_kernel(quadrics,(x,),());assert check['uniform_constraint_rank']==54 and check['kernel'].cols==12;assert(check['kernel']*N[check['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12)
K=s.QQ_I;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in quadrics],*[s.I*z for z in WEDGES])).convert_to(K);actual=[];results=[]
for t0 in [0,-2]:
 vvalue=s.Matrix([(104+27*t0)/s.Integer(64),-s.Rational(7,4),(-8+t0)/s.Integer(8),(2+t0)/s.Integer(4),(-9-t0)/s.Integer(8),-5*t0/s.Integer(4),(50-27*t0)/s.Integer(16),(1-4*t0)/s.Integer(2),-9*(1+t0)/s.Integer(4),(10+5*t0)/s.Integer(4),1,t0]);C=s.zeros(12)
 for co,(i,j)in zip(N*vvalue,PAIRS):C[i,j]=co;C[j,i]=-co
 CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix;rel=frame*TG;actual.append(rel);ww=frame*CC*frame.transpose();W=[co for row in ww.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));data=C.tolist()
 @lru_cache(None)
 def pf(ix):
  if not ix:return s.Integer(1)
  return sum((-1 if j%2==0 else 1)*data[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix)))
 pvalue=pf(tuple(range(6)));assert pvalue==s.Rational(-3 if t0==0 else 3,8)
 values=dict(zip(vv,vvalue));values[h]=1/pvalue
 assert all(s.sympify(text).subs(values)==0 for text in cover['normal_conditions'])
 raw=rel.to_list();primal=[[(i,j,raw[4*i+j][col])for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)];H,_=hilbert(primal,K,6);assert H==[1,4,10,20,35,56,88];results.append({'v11':t0,'v':list(map(str,vvalue)),'original_P':str(pvalue),'original_rank':6,'H_through6':H,'AS':False});print('PASS_ACTUAL_NONAS_CANDIDATE',t0,time.monotonic()-start,flush=True)
J=s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]);L=s.diag(1,s.Rational(1,2),4,2)*J;assert L*L==2*s.eye(4);LL=DM.from_Matrix(s.kronecker_product(L,L)).convert_to(K);assert(LL*actual[0]).hstack(actual[1]).rank()==6
report={'status':'PASS_ENTIRE_LAMBDA2_AS_LOCUS_EMPTY','scope':'ENTIRE fixed canonical formIII projection Q=bc+a²+2ac. Exactly2 normalized P-unit scalarcyclic rank6 geometric candidates per sign, both nonAS (H6=88); therefore NO AS4 algebra for either scalar Nakayama sign. Global classification remains open.','input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'original_QQ_quadratic_necessities':66,'original_degree_five_sources':len(sources),'full_QQ_cover_ideal_identities':13,'cover_polynomial_coefficient_entries':sum(map(len,cover['identities'])),'CAS_required_for_this_replay':False,'original_full_cyclic_constraint_rank':54,'normalized_geometric_candidates':2,'actual_candidates':results,'full_projection_involution_variable_images':['2d','4c','b/2','a'],'actual_involution_swaps_relation_spaces':True,'AS_classes_per_sign':0,'opposite_scalar_Nakayama_sign':'Entire necessity/coverage/growth by Gaussian conjugation','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No complete formIII parameter classification.','Other canonical forms/strata, global coverage and independent audits remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+chr(10));print('PASS_ENTIRE_FORM_III_LAMBDA2_NO_AS4_BOTH_SIGNS',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text('"""Exact whole lambda2 AS-empty classification, with CAS-free QQ identity replay."""\n'+setup+body)
print('CANONICAL_LAMBDA2_EMPTY_GENERATED',ip.stat().st_size)
