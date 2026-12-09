from pathlib import Path
import json,subprocess,hashlib,copy,sympy as S
k,t=S.symbols('k tau');ctx={'k':k,'tau':t}
def poly(s):return S.sympify(s.replace('^','**'),locals=ctx)
def check(r):
 a,b=poly(r['N_a']),poly(r['N_b']);ga,gb=S.Integer(r['g_a']),S.Integer(r['g_b']);ca,cb=S.Rational(r['constant_a']),S.Rational(r['constant_b']);assert ga>0 and gb>0 and ca!=cb
 assert S.expand(a/ga-b/gb)==ca-cb
 assert S.expand(a*gb-b*ga)==poly(r['ZZ_cross_difference'])
 assert len(r['e_a'])==len(r['e_b'])==21 and S.Rational(r['q_a'])!=0 and S.Rational(r['q_b'])!=0
 assert r['source_a']!=r['source_b'];return True
P=json.load(open('work/7830_lookahead_producer_independent_control_certificate.json'));sha=P['twenty_source_frontier_control']['input_raw_sha256'];parent='/tmp/as4-research/7830_wide_twenty_input.bin.gz';toy='work/7834_twenty_source_constant_difference_coefficients.json'
subprocess.run(['work/7832_scan_S21_constant_difference_unit_combinations',parent,toy,sha],check=True,stdout=subprocess.DEVNULL);D=json.load(open(toy));assert D['positive_constant_difference_pairs_ZZ_verified']==38 and len(D['records'])==38
for r in D['records']:assert check(r)
q=subprocess.run(['work/7832_scan_S21_constant_difference_unit_combinations',parent,'/tmp/as4-research/7834_wrong_input_SHA.json','0'*64],capture_output=True,text=True);assert q.returncode and 'RAW SHA' in q.stderr
counts={}
for name in ['work/7832_batch21_constant_difference_coefficients.json','work/7832_batch22_constant_difference_coefficients.json']:
 d=json.load(open(name));assert d['status'].startswith('PASS_EXACT_SMALL_NUMERATOR_');assert len(d['records'])==min(100,d['positive_constant_difference_pairs_ZZ_verified'])
 for r in d['records']:assert check(r)
 counts[name]={'actual_input_raw_sha256':d['input_raw_sha256'],'native_positive_pairs_all_ZZ_checked':d['positive_constant_difference_pairs_ZZ_verified'],'independent_Sympy_recorded_pairs_checked':len(d['records'])}
bad=copy.deepcopy(D['records'][0]);bad['N_a']='('+bad['N_a']+')+1'
try:check(bad)
except AssertionError:pass
else:raise AssertionError('Changed actual coefficient candidate accepted')
r=json.load(open('work/7832_batch22_constant_difference_coefficients.json'))['records'][0];q=S.Rational(r['q_a'])*S.Integer(r['g_a'])/(S.Rational(r['q_b'])*S.Integer(r['g_b']));e=[a-b for a,b in zip(r['e_a'],r['e_b'])]
report={'status':'PASS_COEFFICIENT_UNITIZER_SMALL_TOY_AND_ACTUAL_RECORDED_PAIRS_INDEPENDENT_SYMPY','scanner_source_sha256':hashlib.sha256(Path('work/7832_scan_S21_constant_difference_unit_combinations.cpp').read_bytes()).hexdigest(),'toy_positive_pairs':38,'actual':counts,'wrong_input_full_RAW_SHA_rejected':True,'modified_recorded_actual_N_rejected':True,'current_first_pair':r,'current_first_axpy_lambda_QQ':str(q),'current_first_axpy_lambda_S21_exponents':e,'general_source_operation':'C_a_new=C_a_old-lambda*C_b, lambda=u_a/u_b, u_i=q_i*g_i*product(S21^e_i). Inverse C_a_old=C_a_new+lambda*C_b. The new selected row is u_a*(constant_a-constant_b), a known unit.','scope':'Exact coefficient candidates and a proved elementary basis lemma only. No actual source column has yet been changed, no extra Gaussian pivot accepted, and no target membership or AS necessity claimed.'}
Path('work/7834_constant_difference_unitizer_independent_control_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],counts)
