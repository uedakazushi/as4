from pathlib import Path
import json,gzip,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_open_and_global_extra_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_rational_generator_descent_and_tau2_k2_exclusion';plane='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion'
old=json.load(open('research_inputs/'+parent+'.json'));pins=dict(old['pinned_sha256']);parents=dict(old['parents']);sources=list(old['archive_sources']);dest=Path('research/experiments/checkpoint_6254');dest.mkdir(exist_ok=True)
for p in ['work/6253_tau2_extra_generic_growth.py','work/6253_tau2_extra_generic_growth.txt','work/6253_tau2_extra_generic_growth.json']:
 target=dest/Path(p).name
 if Path(p).stat().st_size>100000:
  with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(Path(p).read_bytes())
 else:shutil.copy2(p,target)
def arc(path,scratch):
 raw=Path(path).read_bytes();data=gzip.decompress(raw)if str(path).endswith('.gz')else raw
 return {'archive':str(path),'scratch_name':scratch,'gzip':str(path).endswith('.gz'),'uncompressed_sha256':hashlib.sha256(data).hexdigest()}
names={r['scratch_name']for r in sources}
for folder,names_to_add in [('checkpoint_6202',['6189_fixed_tau_univariate_congruence_source.py']),('checkpoint_6223',['6208_tau2_univariate_combined_matrix.py','6212_tau2_initial_actual_negative.py','6217_tau2_initial_nine_univariate_kernel.py']),('checkpoint_6239',['6218_tau2_nine_univariate_pullback.py','6230_tau2_nine_membership_matrix.py','6232_tau2_nine_actual_negative.py','6233_tau2_six_univariate_pullback.py','6234_tau2_fixed_six_model.py','6240_tau2_six_membership_matrix.py']),('checkpoint_6252',['6242_tau2_six_actual_negative.py','6243_tau2_five_univariate_pullback.py','6250_tau2_generic_plane_line_split.py','6251_tau2_global_extra_families.py']),('checkpoint_6254',['6253_tau2_extra_generic_growth.py'])]:
 for name in names_to_add:
  assert name not in names;names.add(name);sources.append(arc('research/experiments/'+folder+'/'+name,name))
stages=[]
for prefix,folder,n in [('6209_tau2_initial_integer_positive','checkpoint_6223',3),('6231_tau2_nine_integer_positive','checkpoint_6239',3),('6241_tau2_six_integer_positive','checkpoint_6252',1)]:
 matrix={'6209_tau2_initial_integer_positive':'6208_tau2_univariate_matrix','6231_tau2_nine_integer_positive':'6230_tau2_nine_membership_matrix','6241_tau2_six_integer_positive':'6240_tau2_six_membership_matrix'}[prefix]
 stages.append({'integer_witnesses':['research/experiments/'+folder+'/'+prefix+'.target'+str(a)+'.literal.json.gz'for a in range(n)],'matrix_sha256':hashlib.sha256(Path('work/'+matrix+'.bin').read_bytes()).hexdigest()})
for p in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research_inputs/'+plane+'.json','certificates/'+plane+'_certificate.json']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
parents['certificates/'+parent+'_certificate.json']=json.load(open('certificates/'+parent+'_certificate.json'))['status']
paths=['code/first_I_double_cubic_tau2_open_exclusion.py','code/verify_'+slug+'.py','research/proofs/'+slug.upper()+'.tex']+[r['archive']for r in sources]+[p for s in stages for p in s['integer_witnesses']]+['code/exact_gaussian_rational_function.py']
for p in paths:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
for p,h in pins.items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
inp={'schema_version':1,'scope':'First-I double-root coefficients κ=r³ UNIT, x=(κ+2)/r,y=(2κ+1)/r²,t²=2. In the ORIGINAL selectedPunit/rank6/globalN chart, ALL candidates with H(κ)!=0 are NONAS bothNaks/allroots; H is explicit product of five recorded denominator/kernel/content/splitting polynomials. Additionally the TWO explicit basepointfree degree<=2 polynomial top families Z± have selectedPfaffian32(1±i)κ7 unit and are NONAS at ALL closedκunit, by exact generic H4=37 and polynomial rank specialization. No allclosed originalcandidate exhaustion at Hzeros, othercharts or fullAS4 classification asserted.','parents':parents,'fixed_parent_input':'research_inputs/'+parent+'.json','archive_sources':sources,'necessity_stages':stages,'pinned_sha256':dict(sorted(pins.items())),'limitations':['Hzeros may contain additional original candidate components; necessity denominators have not been covered there.','Two global explicit families allclosed NONAS does not imply entire tau2 curve classified.','Other selectedPzero charts and remaining coefficient strata/full AS4 classification remain open.','Independent audit, proof-assistant verification and novelty remain open.']}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n');print('PREPARED_TAU2_OPEN_GLOBAL_EXTRA_INPUT',len(pins),'pins',flush=True)
