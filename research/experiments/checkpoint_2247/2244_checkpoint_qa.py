import json,hashlib,re
from pathlib import Path
rows=[]
for kind,expected in [('plan',0),('notes',3),('paper',3)]:
 name=f'as4_{kind}_ja_20261024_v1';assert f'BUILT: {name}.pdf' in Path(f'work/2240_pdf_{["plan","notes","paper"].index(kind)}.log').read_text()
 content=Path(f'build/{name}.log').read_text();bad=re.findall(r'There were undefined|Reference .* undefined|Rerun to get|Label\(s\) may have changed|^!',content,re.M)
 row={'name':name,'overfull':content.count('Overfull'),'warnings':len(re.findall('Warning',content)),'bad':bad};assert not bad and row['overfull']==expected,row;rows.append(row)
claims=json.load(open('research/CLAIMS.json'))['claims'];byid={c['id']:c for c in claims};seen=set();visiting=set()
def visit(ident):
 assert ident not in visiting,ident
 if ident in seen:return
 visiting.add(ident)
 for dep in byid[ident].get('dependencies',[]):assert dep in byid;visit(dep)
 visiting.remove(ident);seen.add(ident)
for ident in byid:visit(ident)
checked=[]
def check(obj):
 if isinstance(obj,dict):
  if 'script' in obj and 'script_sha256' in obj:
   p=Path(obj['script']);assert p.is_file(),str(p);assert hashlib.sha256(p.read_bytes()).hexdigest()==obj['script_sha256'],str(p);checked.append(str(p))
  for v in obj.values():check(v)
 elif isinstance(obj,list):
  for v in obj:check(v)
for slug in ['binomial_projection_atlas','jordan_zero_complete','jordan_one_excluded','full_projection_atlas','diagonal_boundary_family','diagonal_main_regular','diagonal_involution_complete','diagonal_two_even_reduction','traceful_squared_involution_excluded','diagonal_complete','traceful_squared_exception_reduction','diagonal_one_excluded','full_q_complete']:
 obj=json.load(open('certificates/scalar_quarter_rankone_'+slug+'_certificate.json'));assert obj['status']=='PASS';check(obj)
for slug in ['uniform_pencil_atlas','unbalanced_triple_complete','unbalanced_double_q_atlas','unbalanced_double_main_zero_complete','unbalanced_double_main_ab_complete','unbalanced_double_curve_zero_complete','unbalanced_double_boundary_complete','unbalanced_double_curve_linear_reduction','unbalanced_double_curve_rational_candidates','unbalanced_double_curve_candidate_cover','unbalanced_double_curve_regular_family','unbalanced_double_curve_complete','balanced_nondeg_q_atlas','balanced_nondeg_uniform_kernels']:
 obj=json.load(open('certificates/scalar_quarter_two_point_'+slug+'_certificate.json'));assert obj['status']=='PASS';check(obj)

for slug in ['linear_reduction','regular_family']:
 obj=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_'+slug+'_certificate.json'))
 for key in ['QQ_witness','quadratic_generation_witness','fixed_zero_curve_dependency']:
  if key in obj:
   p=Path(obj[key]);assert hashlib.sha256(p.read_bytes()).hexdigest()==obj[key+'_sha256']
obj=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_complete_certificate.json'))
for row in obj['previous_complete_dependencies']:assert hashlib.sha256(Path(row['path']).read_bytes()).hexdigest()==row['sha256']
assert obj['candidate_cover']['status']==obj['family_regularity']['status']=='PASS'

report={'status':'PASS','pdfs':rows,'checked_new_CAS_hashes':checked,'claim_dependency_DAG_count':len(seen),'formal_verifiers':'2105entireD0/2117D1annihilator/2118entireD1excluded/2120atlas/2121ninecompletePASS','filtration_helper_regressions':'2007S0 and2015balancedrankoneall3chartsPASS','global_classification':'OPEN;balancedrankoneextraQcomplete,otherpencils/rankdrops/generalbase/auditsremain'}
Path('work/2244_checkpoint_qa.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,ensure_ascii=False),flush=True)
