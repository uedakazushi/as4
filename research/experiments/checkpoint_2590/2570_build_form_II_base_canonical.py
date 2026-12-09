from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_base_complete'
records=[json.loads(gzip.decompress(Path('work/2567_form_II_character_'+str(ch)+'_QQ.json.gz').read_bytes()))for ch in range(3)]
cover=json.loads(gzip.decompress(Path('work/2569_form_II_base_ideal_membership_lift.json.gz').read_bytes()))
deps={p:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in ['certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_q_atlas_certificate.json']}
literal={'characters':records,'cover_ideal_membership':cover,'proved_dependencies':deps};Path('research_inputs/'+slug+'.json.gz').write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),9,mtime=0))
setup=Path('work/2567_form_II_base_QQ_necessities.py').read_text();setup=setup[setup.index('import sys,'):setup.index('def rows(')]
a=setup.index('parser=');b=setup.index(';start=time.monotonic()',a)
setup=setup[:a]+"ROOT=Path(__file__).resolve().parents[1];SLUG='"+slug+"';ip=ROOT/'research_inputs'/(SLUG+'.json.gz');literal=json.loads(gzip.decompress(ip.read_bytes()));vc=[0,2,1,0,2,1,1,0,2,0,2,1];fw=[2,1,0,0,2,1,2,2,1,1,0,0]"+setup[b:]
setup=setup.replace("sys.path.insert(0,'code')","sys.path.insert(0,str(Path(__file__).resolve().parent))").replace('d=json.loads(Path(','d=json.loads((ROOT/')
a=setup.index("P=conv(");prefix=setup[:a];body=setup[a:];body=body[:body.index(';mons=')];body=body.replace("gf['records'][character]['rational_proposals']","record['relations']")
verify='''
for name,digest in literal['proved_dependencies'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
assert N[r['compact_free_rows'],:]==s.eye(12)
allrelations=[];sourcecounts=[]
for character,record in enumerate(literal['characters']):
'''+''.join(' '+line+'\n'for line in body.splitlines())+'''
 witness=record['witness'];assert witness['status']=='PASS'and witness['source_count']==len(sources)
 assert witness['target_hashes']==[polynomial_hash(p)for p in targets]
 for j,digest in witness['source_hashes'].items():assert polynomial_hash(sources[int(j)])==digest
 ctx=native['context'];nsources=[ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in pp.items()})for pp in sources]
 assert len(targets)==len(witness['identities'])==[23,23,20][character]
 for target,terms in zip(targets,witness['identities']):
  answer=sum((fmpq(term['coefficient'])*nsources[term['source']]for term in terms),ctx.constant(0));expected=ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in target.items()});assert answer==expected
 allrelations.extend(record['relations']);sourcecounts.append(len(sources));print('PASS_FORM_II_ORIGINAL_QQ_CHARACTER',character,flush=True)
'''
q2=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_mixed_correction_two_empty.py').read_text();part=q2[q2.index('ctx2='):q2.index('# If v10=0')];part=part.replace("literal['quadratic_necessities']['relations']","allrelations").replace('==13','==12').replace('PASS_ALL13','PASS_ALL12')
part+="assert cover['normal_conditions']==['v11','v9','v8-v10','v7','v6','v5','2*v4-v10','v3','v2','v1+v10','v0','v10**3*h+1']\n"
iv=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_single_correction_complete.py').read_text();actual=iv[iv.index('C=CZ.subs'):iv.index('rank={')]
actual=actual.replace('C=CZ.subs(z,0);','C=s.zeros(12)\nfor co,(i,j)in zip(N*vvalue,PAIRS):C[i,j]=co;C[j,i]=-co\n').replace('b*c+a*a','b*b+b*c')
actual+="rank={0:0,1:1,3:2,2:3};rules={(1,0):{(0,1):ii},(3,0):{(0,3):-ii},(3,1):{(1,3):-ii,(0,0):1+ii},(2,0):{(0,2):ii,(3,3):1-ii},(2,1):{(1,2):-ii,(1,1):-(1+ii),(0,3):K.convert(2)},(2,3):{(3,2):-ii,(1,3):K.convert(-2),(0,0):K.convert(2)}}\nfor word,replacement in rules.items():\n assert rank[word[0]]>rank[word[1]]\n for target in replacement:assert tuple(rank[j]for j in target)<tuple(rank[j]for j in word)\n"
more=iv[iv.index('def plus('):iv.index('report=')].replace('b*c+a*a','b*b+b*c')
report='''
weights=[0,2,2,1];relation_weights=[2,1,0,0,2,1]
for col in range(6):
 for row,co in enumerate(raw):
  if co[col]:i,j=divmod(row,4);assert(weights[i]+weights[j])%3==relation_weights[col]
values={native['context'].gens()[j]:fmpq(str(vvalue[j]))for j in range(12)}
Pvalue=native['SS'].subs(values);assert Pvalue==-1
report={'status':'PASS','scope':'ENTIRE fixed canonical formII base Q=b²+bc, x=y=0. Exactly one AS4 class per scalar Nakayama sign; full gradedAutGm×mu3. General formII/global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_QQ_necessities':66,'source_counts_by_character':sourcecounts,'QQ_cover_identities':12,'cover_coefficient_entries':sum(map(len,cover['identities'])),'full_original_cyclic_kernel_rank':54,'normalized_geometric_candidates_per_sign':1,'candidate_v':list(map(str,vvalue)),'original_P':'-1','PBW_order':['a','b','d','c'],'PBW_rules':{str(word):{str(target):str(co)for target,co in rhs.items()}for word,rhs in rules.items()},'exact_PBW_overlaps':overlaps,'original_flattening_ranks':flattening,'original_quadratic_dual_H':dual_H,'C3_variable_weights':weights,'C3_relation_weights':relation_weights,'full_graded_Aut':'Gm×mu3','proved_dependencies':literal['proved_dependencies'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['General formsI/II, genericIII ambient coverage, other strata/global coverage and independent audits remain open.','Only graded automorphism group; Bell–Zhang only ordinary isomorphism existence.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+chr(10));print('PASS_ENTIRE_FORM_II_BASE_ONE_AS4_PER_SIGN_FULL_GRADED_AUT_Gm_mu3',time.monotonic()-start,flush=True)
'''
imports="import hashlib\nfrom functools import lru_cache\nfrom sympy.polys.matrices import DomainMatrix as DM\nfrom flint import fmpq_mpoly_ctx\nfrom scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT\nfrom verify_cy_three_commutators_reduction import tensor_quad\nfrom verify_scalar_large_commutators import K as WEDGES\n"
point="vvalue=s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,0,1,0,1,0]);a,b,c,dd=Y\n"
Path('code/verify_'+slug+'.py').write_text('"""Whole fixed formII base classification with original QQ identities and PBW."""\n'+prefix+imports+verify+part+point+actual+more+report)
