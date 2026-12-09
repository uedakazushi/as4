from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_single_correction_complete';record=json.loads(gzip.decompress(Path('work/2508_fixed_IV_exact_quadratic_witness.json.gz').read_bytes()));record['proved_dependencies']={name:hashlib.sha256(Path(name).read_bytes()).hexdigest()for name in ['certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_q_atlas_certificate.json']};ip=Path('research_inputs')/(slug+'.json.gz');ip.write_bytes(gzip.compress(json.dumps(record,separators=(',',':')).encode(),9,mtime=0))
setup=Path('work/2508_fixed_IV_exact_quadratic_witness.py').read_text();setup=setup[setup.index('import sys,'):setup.index('prime=1009')];setup=setup[:setup.rfind(';')+1] if False else setup
# The extraction ends on a semicolon-separated assignment; remove only the last separator.
setup=setup.rstrip().rstrip(';')+'\n'
setup=setup.replace("sys.path.insert(0,'code')","sys.path.insert(0,str(Path(__file__).resolve().parent))")
setup=setup.replace('start=time.monotonic();d=json.loads(Path(',"ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();d=json.loads((ROOT/")
# Path certificate read closes the root expression with its existing parenthesis.
verify='''
assert N[r['compact_free_rows'],:]==s.eye(12)
SLUG='scalar_quarter_two_point_balanced_nondeg_single_correction_complete'
ip=ROOT/'research_inputs'/(SLUG+'.json.gz');literal=json.loads(gzip.decompress(ip.read_bytes()))
for name,digest in literal['proved_dependencies'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
assert literal['relations']==list(map(str,relations));witness=literal['witness'];assert witness['status']=='PASS'and witness['source_count']==len(sources)
assert witness['target_hashes']==[polynomial_hash(p)for p in targets]
for j,digest in witness['source_hashes'].items():assert polynomial_hash(sources[int(j)])==digest
ctx=native['context'];nsources=[ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in pp.items()})for pp in sources]
for target,terms in zip(targets,witness['identities']):
 answer=ctx.constant(0)
 for term in terms:answer+=fmpq(term['coefficient'])*nsources[term['source']]
 expected=ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in target.items()});assert answer==expected
assert len(witness['identities'])==11
print('PASS_FIXED_IV_ALL_ELEVEN_ORIGINAL_QQ_NECESSITY_IDENTITIES',time.monotonic()-start,flush=True)
# The eleven necessary quadrics first force v7=v9=v11=v5=v2=0.
# The remaining Pfaffian is v10*(v1*v8-v3*v6), so v10 is nonzero.
# Six further necessities give the stated normalized candidate except v0.
zero={2,5,7,9,11};reduced=R.from_dict({m:c for m,c in P.items()if not any(m[j]for j in zero)})
assert reduced==v[10]*(v[1]*v[8]-v[3]*v[6])
'''
actual=Path('work/2509_fixed_IV_exact_PBW_and_cover.py').read_text();actual=actual[actual.index("z=s.Symbol('z')"):actual.index('report=')]
# Same specialized kernel, now compute the actual tensor and six PBW rules.
actual=actual.replace('assert nonzero and s.gcd_list(border)in [z,z*z]','assert nonzero==[((6,8),"-z/2")]')
actual=actual.replace("'z'","'z'")
extra='''
# Fresh original cyclic kernel reconstruction establishes full linear coverage.
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
check=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a],(x,),())
assert check['uniform_constraint_rank']==54 and check['kernel'].cols==12
assert(check['kernel']*N[check['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12)
# PBW supplies Koszulness; the exact quadratic dual equals the apolar Frobenius algebra.
from exact_multivariate_hilbert import hilbert
orth=relations.transpose().nullspace().to_list();dual=[[(i,j,row[4*i+j])for i,j in itertools.product(range(4),repeat=2)if row[4*i+j]]for row in orth];dual_H,_=hilbert(dual,K,5);assert dual_H==[1,4,6,4,1,0]
assert all(K.convert(s.conjugate(K.to_sympy(W[RIGHT[j]])))-ii*K.convert(s.conjugate(K.to_sympy(W[j])))==K.zero for j in range(256))
report={'status':'PASS','scope':'ENTIRE canonical balanced nondegenerate formIV fixed projection Q=bc+a². Exactly ONE AS4 class per scalar Nakayama sign, full gradedAutGm. Other forms/general/global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_cyclic_kernel_rank':54,'original_QQ_necessary_identities':11,'original_degree_five_source_count':len(sources),'normalized_geometric_candidates_per_sign':1,'candidate_v':['0','-1','0','0','-1/2','0','0','0','-1','0','1','0'],'original_P':str(P),'final_original_border_after_normalization':'Pf(0,1,2,3,4,5,6,8)=−v0/2','PBW_order':['b','a','d','c'],'PBW_rules':{str(word):{str(target):str(co)for target,co in rhs.items()}for word,rhs in rules.items()},'exact_PBW_overlaps':overlaps,'original_flattening_ranks':flattening,'original_quadratic_dual_H':dual_H,'full_graded_Aut':'Gm','AS_recognition':'Six original relations equal six ordered quadratic PBW rules; all4 overlaps resolve => Koszul/HS4. Exact dual14641/zero5 equals original apolar Frobenius algebra, yielding AS4 by quadratic duality.','proved_dependencies':literal['proved_dependencies'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Other canonical forms, general corrections, global coverage and independent audits remain open.','Only graded automorphism group; ordinary isomorphism existence via Bell–Zhang.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS_ENTIRE_FIXED_IV_ONE_AS4_CLASS_PER_SIGN_FULL_GRADED_AUT_Gm',time.monotonic()-start,flush=True)
'''
imports='import hashlib\nfrom functools import lru_cache\nfrom sympy.polys.matrices import DomainMatrix as DM\nfrom scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT\nfrom verify_cy_three_commutators_reduction import tensor_quad\nfrom verify_scalar_large_commutators import K as WEDGES\n'
Path('code/verify_'+slug+'.py').write_text('"""Exact complete fixed Q=bc+a² classification, with actual QQ identities and PBW."""\n'+setup+imports+verify+actual+extra)
print('FIXED_IV_CANONICAL_GENERATED',ip.stat().st_size,'bytes','QQ witness nonzero coefficients',sum(map(len,record['witness']['identities'])))
