from pathlib import Path
import json,sys,importlib,subprocess,struct,gzip,hashlib,os,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
sys.path.insert(0,'work');units=importlib.import_module('8182_known_S21_polynomial_weight_units');compiler=importlib.import_module('8143_sparse_pool_R_circuit_compiler_with_subsets')
for f,F in zip(SF,units.factors):assert S.Poly(f,k,t,domain='QQ').as_dict()=={e:S.Rational(str(q))for e,q in F.to_dict().items()}
positive=[S.Integer(1),-S.Rational(7,11)*k**3*(t-2)**2,(k-1)*(t-4),(k*k-k*t+2*k+1)**2,(k+5)*t-6*k+6]
for p in positive:
 info=units.decompose(S.Poly(p,k,t,domain='QQ').as_dict());assert info is not None and S.Poly(S.Rational(info['q'])*S.prod(f**e for f,e in zip(SF,info['powers'])),k,t,domain='QQ')==S.Poly(p,k,t,domain='QQ')
for p in [S.Integer(0),k+7,t+7,(k-1)*(k+7)]:assert units.decompose(S.Poly(p,k,t,domain='QQ').as_dict())is None
W=t+7;N1=2*(k+1)*W-1;N2=-2*(k-1)*W+1;assert S.expand((k-1)*N1+(k+1)*N2)==2
base='work/8186_S21_anchor';fresh=base+'_fresh.json';Path(fresh).write_text(json.dumps(dict(input_raw_sha256='0'*64,records=[dict(source=key,word=16,q='1',e=[0]*21,N=[[a,b,str(n)]for(a,b),n in S.Poly(p,k,t).terms()])for key,p in [(10,N1),(20,N2)]])))
target=base+'_one_target.json';Path(target).write_text(json.dumps(dict(targets=[dict(powers=[0]*21)])))
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr);return p
run(['.venv/bin/python','work/8034_find_polynomial_weight_known_unit_combinations.py',fresh,base+'_old.json','1',target]);assert not json.load(open(base+'_old.json'))['candidates']
run(['.venv/bin/python','work/8184_find_all_S21_anchor_unit_combinations.py',fresh,base+'_new.json','1',target]);r=json.load(open(base+'_new.json'));assert len(r['candidates'])==1 and r['candidates'][0]['unit_anchor_source']in [10,20]
C={10:{16:S.expand(N1),64:k+9},20:{16:S.expand(N2),64:t+9}}
for key,scale in [(6000,S.Integer(1)),(6001,k),(6002,t+7)]:C[key]={w:S.expand(scale*((k-1)*C[10][w]+(k+1)*C[20][w]))for w in [16,64]}
parent=base+'_input.bin.gz';ih=save(parent,matrix(C,2));d=json.load(open(fresh));d['input_raw_sha256']=ih;Path(fresh).write_text(json.dumps(d));r['input_raw_sha256']=ih;Path(base+'_new.json').write_text(json.dumps(r))
run(['.venv/bin/python','work/8185_prepare_all_S21_anchor_unit_candidates.py',base+'_new.json',fresh,base, '1']);candidate=json.load(open(base+'_actual_candidates.json'))[0]
prefix=base+'_actual';fd=os.memfd_create('as4_all_S21_anchor_actual',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
run(['work/8005_native',parent,candidate['file'],prefix,ih,candidate['raw_sha256'],str(candidate['source_a']),'16',f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(prefix+'_report.json'));assert P['all_targets_zero']
run(['work/7958_codec',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_V',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'verify'],[fd]);raw=os.pread(fd,os.fstat(fd).st_size,0);os.close(fd)
fd=os.memfd_create('as4_all_S21_anchor_fresh_W',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);run(['work/8006_native',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_W',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'restore'],[fd]);assert os.pread(fd,os.fstat(fd).st_size,0)==raw;os.close(fd)
full=dict(full_parent_raw_sha256=ih,projected_root_raw_sha256=ih,active_raw_sha256=ih,initial_keys=list(C),targets=3,cycles=[]);fp=base+'_full_ledger.json';Path(fp).write_text(json.dumps(full))
cycle=dict(input_raw_sha256=ih,output_raw_sha256=P['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=P['trace_raw_sha256'],completed_steps=1);pool=dict(full);pool.update(active_raw_sha256=P['output_raw_sha256'],cycles=[cycle]);lp=base+'_pool_ledger.json';Path(lp).write_text(json.dumps(pool));report=compiler.compile_sparse_pool(fp,lp,base+'_R.gz')
run(['work/7947_verify_full_target_R_linear_circuit',parent,base+'_R.gz',base+'_full_R',ih,report['circuit_raw_sha256']]);assert json.load(open(base+'_full_R.json'))['all_full_original_targets_zero']
run(['.venv/bin/python','work/8185_prepare_all_S21_anchor_unit_candidates.py','work/8126_pool_after2_general_degree2_candidates.json','work/8124_candidate_pool_cycle001_s2_fresh_small_numerators.json','work/8186_monomial_compat','4']);a=json.load(open('work/8127_pool_actual_compound_candidates.json'));b=json.load(open('work/8186_monomial_compat_actual_candidates.json'));assert[a['raw_sha256']for a in a]==[b['raw_sha256']for b in b]
Path('work/8186_all_S21_anchor_certificate.json').write_text(json.dumps(dict(status='PASS_ALL_S21_POLYNOMIAL_COEFFICIENT_ANCHORS_EXACT_FACTOR_RECONSTRUCTION_NATIVE_P_V_ACTUAL_DELETE_W_AND_FULL_R',declared_factor_table_matches_independent_actual_context=True,positive_unit_examples=len(positive),negative_nonunit_examples=4,old_monomial_anchor_search_misses_same_two_source_unit_identity=True,new_search_recognizes_k_minus_one_and_k_plus_one_coefficients=True,independent_literal_R_scalars_verified=True,actual_all_targets_zero_V_and_actual_deleted_output_W=True,full_original_R_circuit_all_targets_zero=True,all_four_previous_monomial_candidate_literal_SHA_unchanged=True,large_AS4_use_not_yet_applied=True),indent=2)+'\n');print('ALL_S21_ANCHOR_CONTROLS_PASS')
