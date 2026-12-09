from pathlib import Path
import json,gzip,hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation';D=json.loads(Path('work/2983_iterated_cubic_extraction.json').read_text());Q=json.loads(Path('work/2972_functional_quartic_module.json').read_text());V=json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text());U=json.loads(Path('work/2989_new_cubic_unit_coefficient.json').read_text());seen=set();zseen=set();leaves=set()
def need(i):
 if i in seen:return
 seen.add(i)
 if i<480:return
 n=Q['basis_DAG'][i]
 for j in n.get('sources',[n.get('source')]):leaves.add(j)
 for j,c in n['reductions']:need(j)
def zneed(i):
 if i in zseen:return
 zseen.add(i);n=D['zero_basis_DAG'][i]
 for j in n.get('sources',[n.get('source')]):need(j)
 for j,c in n['reductions']:zneed(j)
for n in D['cubic_DAG']:
 need(n['source'])
 for j,c in n['reductions']:zneed(j)
assert all(495<=i<687 for i in leaves)
w={'full_basis_indices':sorted(seen),'quartic_DAG':{str(i):Q['basis_DAG'][i]for i in seen if i>=480},'zero_restriction_DAG':{str(i):D['zero_basis_DAG'][i]for i in zseen},'new_cubic_DAG':D['cubic_DAG'][0],'expected_cubic':V['results'][0]['new_cubic'],'unit_monomial':U['unit_coefficients'][0][0],'unit_coefficient':U['unit_coefficients'][0][1],'source_indices':sorted(leaves)}
wp=Path('research_inputs')/(SLUG+'_witnesses.json.gz')
with gzip.open(wp,'wt',compresslevel=9)as st:json.dump(w,st,separators=(',',':'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
dep='code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules.py';inp='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules.json'
lit={'scope':'R=QQ[xi^+-1,eta^+-1]. Original quartic Pf ideal I. A global cubic B17 has S^2*B17 in I5 but S*B17 not in I4, uniformly at all characteristic-zero closed base points. No P inverse. No full saturation or candidate completeness claim.','module_verifier':dep,'module_verifier_sha256':sha(dep),'module_input':inp,'module_input_sha256':sha(inp),'witness_bundle':str(wp),'witness_bundle_sha256':sha(wp)}
Path('research_inputs',SLUG+'.json').write_text(json.dumps(lit,indent=2)+'\n');print('WITNESS',wp.stat().st_size,len(seen),len(zseen))
