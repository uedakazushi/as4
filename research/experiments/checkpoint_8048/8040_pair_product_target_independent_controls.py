from pathlib import Path
import json,subprocess,os,fcntl,hashlib,importlib.util,sympy as S
exec(Path('work/8035_polynomial_weight_scalars_and_controls.py').read_text().split("r=json.load")[0])
targets=json.load(open('work/8039_approved_pair_product_unit_targets.json'))['targets'];seen=set()
for target in targets:
 powers=target['powers'];assert len(powers)==21 and all(isinstance(e,int)and 0<=e<=8 for e in powers)
 poly=S.Poly(S.prod(f**e for f,e in zip(SF,powers)),k,t,domain='ZZ')
 assert S.expand(poly.as_expr()-S.sympify(target['label'],locals={'k':k,'tau':t}))==0
 token=tuple(poly.terms());assert token not in seen;seen.add(token)
# Both common zeros of the toy source ideal exclude every old target.
old={};exec(Path('work/8020_find_QQ_known_unit_polynomial_combinations.py').read_text().split('units=targets();data=')[0],old)
for U in old['targets']():
 F=sum(S.Rational(str(q))*k**a*t**b for(a,b),q in U['terms'].items())
 assert any(F.subs({k:a,t:b})!=0 for a,b in [(1,-1),(-1,1)])
assert not json.load(open('work/8040_toy_previous129.json'))['candidates']
toy=json.load(open('work/8040_toy_pair699.json'))['candidates'][0]
assert S.expand(S.sympify(toy['target_unit_polynomial'])-(k*k-1))==0
base='/tmp/as4-research/8040_pair_product';cols={10:{16:k+t,256:k+11},20:{16:k*t+1,256:t+11}}
cols[6000]={w:S.expand(k*cols[10][w]-cols[20][w])for w in [16,256]}
parent=base+'_root_matrix.bin.gz';ih=save(parent,matrix(cols,2));scalar=prepare(toy,base+'_scalar.gz',ih)
fd=os.memfd_create('as4_pair_product',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);prefix=base+'_native'
def run(args,fds=[]):
 q=subprocess.run(args,pass_fds=fds,capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
run(['work/8005_native',parent,scalar['file'],prefix,ih,scalar['raw_sha256'],str(scalar['source_a']),'16',f'/proc/self/fd/{fd}'],[fd])
R=json.load(open(prefix+'_report.json'));assert R['all_targets_zero'];os.lseek(fd,0,os.SEEK_SET);raw=os.read(fd,1048576);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256'];fcntl.fcntl(fd,1033,15)
run(['work/7958_codec',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_replay',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],[fd]);os.close(fd)
fd=os.memfd_create('as4_pair_product_restore',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
run(['work/8006_native',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_restore',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],[fd]);os.lseek(fd,0,os.SEEK_SET);assert os.read(fd,1048576)==raw;os.close(fd)
chain=dict(projected_root_raw_sha256=ih,full_parent_raw_sha256=ih,full_parent_prefix=base+'_root',active_raw_sha256=R['output_raw_sha256'],cycles=[dict(input_raw_sha256=ih,output_raw_sha256=R['output_raw_sha256'],output_prefix=prefix,literal_trace_raw_sha256=R['trace_raw_sha256'],completed_steps=1)])
lp=base+'_ledger.json';Path(lp).write_text(json.dumps(chain));sp=importlib.util.spec_from_file_location('compiler','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);cp=base+'_circuit.gz';report=m.compile_chain(lp,cp)
run(['work/7947_verify_full_target_R_linear_circuit',parent,cp,base+'_full_R',ih,report['circuit_raw_sha256']])
data=json.load(open('work/8022_after_unit_batch_fresh_small_numerators.json'));bykey={(a['source'],a['word']):a for a in data['records']};found=json.load(open('work/8039_unit7_degree2_pair_product_candidates.json'));checks=0
assert found['input_raw_sha256']==data['input_raw_sha256']
for c in found['candidates']:
 total=0;U=sum(S.Rational(q)*k**a*t**b for a,b,q in c['target_unit_N'])
 assert S.expand(U-S.prod(f**e for f,e in zip(SF,c['target_known_S21_powers'])))==0
 for x in c['coefficients']:
  old=bykey[x['source'],c['word']];assert (old['N'],old['q'],old['e'])==(x['actual_N'],x['q'],x['e'])
  a=sum(S.Rational(q)*k**i*t**j for i,j,q in x['polynomial_weight']);N=sum(S.Integer(n)*k**i*t**j for i,j,n in old['N']);total+=a*N;checks+=1
 assert S.expand(total-U)==0
 assert len(next(x for x in c['coefficients']if x['source']==c['unit_anchor_source'])['polynomial_weight'])==1
 x=c['coefficients'][0];N=sum(S.Integer(n)*k**i*t**j for i,j,n in x['actual_N']);assert S.expand(total+N-U)!=0
Path('work/8040_pair_product_independent_certificate.json').write_text(json.dumps(dict(status='PASS_APPROVED_PAIR_PRODUCTS_ALL_SYMPY_IDENTITIES_AND_EXPLICIT_TWO_POINT_OLD_TARGET_OBSTRUCTION_AND_ACTUAL_FULL_R_TOY',approved_product_targets=len(targets),actual_candidates=len(found['candidates']),actual_source_polynomial_identities=checks,actual_weight_tamper_negatives=len(found['candidates']),old129_targets_each_nonzero_at_some_common_source_zero=True,toy_known_unit_target='(k-1)*(k+1)',toy_actual_native_P_V_actual_RAW_delete_restore_and_original_full_R_target_zero=True,new_localization_factors=[],actual_research_operation_applied=False),indent=2)+'\n')
print('PAIR_PRODUCT_TARGETS_INDEPENDENT_CONTROLS_PASS',len(targets),len(found['candidates']),checks,flush=True)
