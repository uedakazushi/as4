from pathlib import Path
import os,fcntl,struct,gzip,json,hashlib,subprocess,importlib.util,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
data=json.load(open('work/8018_source_E02_fresh_small_numerators.json'));out=json.load(open('work/8020_source_E02_known_unit_polynomial_candidates.json'));rs={(r['source'],r['word']):r for r in data['records']};checks=0
for candidate in out['candidates']:
 U=sum(S.Rational(c)*k**a*t**b for a,b,c in candidate['target_unit_N'])
 assert S.Poly(S.expand(U-S.prod(f**e for f,e in zip(SF,candidate['target_known_S21_powers']))),k,t).is_zero
 total=0
 for c in candidate['coefficients']:
  r=rs[c['source'],candidate['word']];assert r['q']==c['q']and r['e']==c['e']and r['N']==c['actual_N']
  total+=S.Rational(c['QQ_weight'])*sum(S.Integer(n)*k**a*t**b for a,b,n in r['N']);checks+=1
 assert S.Poly(S.expand(total-U),k,t).is_zero
 c=candidate['coefficients'][0];N=sum(S.Integer(n)*k**a*t**b for a,b,n in c['actual_N']);assert not S.Poly(S.expand(total+N-U),k,t).is_zero
base='/tmp/as4-research/8021_unit_polynomial';cols={10:{16:k+t,256:k+11},20:{16:k-t,256:t+11}}
cols[6000]={w:S.expand((k+7)*(cols[10][w]+cols[20][w]))for w in [16,256]}
parent=base+'_root_matrix.bin.gz';ih=save(parent,matrix(cols,2))
records=[dict(source=j,word=16,q='1',e=[0]*21,N=[[a,b,str(n)]for(a,b),n in S.Poly(cols[j][16],k,t).terms()])for j in [10,20]]
fixture=base+'_rows.json';Path(fixture).write_text(json.dumps(dict(records=records,input_raw_sha256=ih)))
subprocess.run(['.venv/bin/python','work/7891_find_QQ_multi_source_constant_unit_combinations.py',fixture,base+'_old.json'],check=True,stdout=subprocess.DEVNULL)
assert json.load(open(base+'_old.json'))['rows_with_exact_unit_combination']==0
subprocess.run(['.venv/bin/python','work/8020_find_QQ_known_unit_polynomial_combinations.py',fixture,base+'_new.json'],check=True,stdout=subprocess.DEVNULL)
candidate=json.load(open(base+'_new.json'))['candidates'][0];assert candidate['source_count']==2 and candidate['target_unit_polynomial']in ['k','tau']
A=candidate['coefficients'][0];B=candidate['coefficients'][1];lam=-S.Rational(B['QQ_weight'])/S.Rational(A['QQ_weight'])
scalar=base+'_scalars.gz';sh=save(scalar,struct.pack('<IIII',0x41533456,21,0,1)+struct.pack('<II',B['source'],1)+item(0,1,lam))
fd=os.memfd_create('as4_known_unit_poly',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
prefix=base+'_native'
q=subprocess.run(['work/8005_native',parent,scalar,prefix,ih,sh,str(A['source']),'16',f'/proc/self/fd/{fd}'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
R=json.load(open(prefix+'_report.json'));assert R['all_targets_zero'];os.lseek(fd,0,os.SEEK_SET);raw=os.read(fd,1048576);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256'];fcntl.fcntl(fd,1033,15)
q=subprocess.run(['work/7958_codec',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_literal_replay',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr);os.close(fd)
chain=dict(projected_root_raw_sha256=ih,full_parent_raw_sha256=ih,full_parent_prefix=base+'_root',active_raw_sha256=R['output_raw_sha256'],cycles=[dict(input_raw_sha256=ih,output_raw_sha256=R['output_raw_sha256'],output_prefix=prefix,literal_trace_raw_sha256=R['trace_raw_sha256'],completed_steps=1)])
lp=base+'_ledger.json';Path(lp).write_text(json.dumps(chain));sp=importlib.util.spec_from_file_location('compiler','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);cp=base+'_circuit.gz';report=m.compile_chain(lp,cp)
q=subprocess.run(['work/7947_verify_full_target_R_linear_circuit',parent,cp,base+'_original_full_R',ih,report['circuit_raw_sha256']],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
negative=dict(records=[dict(source=10,word=16,q='1',e=[0]*21,N=[[1,0,'1'],[0,0,'7']])],input_raw_sha256='0'*64);p=base+'_unknown_factor.json';Path(p).write_text(json.dumps(negative))
subprocess.run(['.venv/bin/python','work/8020_find_QQ_known_unit_polynomial_combinations.py',p,base+'_unknown_factor_result.json'],check=True,stdout=subprocess.DEVNULL)
assert json.load(open(base+'_unknown_factor_result.json'))['rows_with_unit_candidate']==0
Path('work/8021_known_unit_polynomial_independent_certificate.json').write_text(json.dumps(dict(status='PASS_KNOWN_S21_UNIT_POLYNOMIAL_SYNTHESIS_INDEPENDENT_SYMPY_AND_ACTUAL_FULL_R_MEMBERSHIP_TOY',actual_candidate_count=len(out['candidates']),actual_independent_QQ_source_terms_checked=checks,actual_changed_weight_negatives=len(out['candidates']),all_target_polynomials_are_products_of_approved_S21_factors=True,homogeneous_two_source_toy_constant1_impossible_but_unit_found=True,toy_actual_unit_Gauss_native_full_output_and_original_full_R_target_zero=True,unapproved_kplus7_factor_not_inverted=True,actual_research_candidate_matrix_operation_applied=False),indent=2)+'\n')
print('KNOWN_UNIT_POLYNOMIAL_ALL_INDEPENDENT_CONTROLS_PASS',checks)
