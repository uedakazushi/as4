from pathlib import Path
from fractions import Fraction as F
import json,struct,gzip,hashlib,subprocess,os,fcntl,importlib.util,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
def prepare(candidate,path,inputsha):
 A=next(x for x in candidate['coefficients']if x['source']==candidate['unit_anchor_source'])
 assert len(A['polynomial_weight'])==1
 aa,ab,aq=A['polynomial_weight'][0];anchor=S.Rational(aq);anchor_e=[aa,ab]+[0]*19
 others=[x for x in candidate['coefficients']if x!=A];raw=struct.pack('<IIII',0x41533456,21,0,len(others));literals=[]
 for B in others:
  weight=sum(S.Rational(q)*k**a*t**b for a,b,q in B['polynomial_weight'])
  content,primitive=S.Poly(weight,k,t,domain='QQ').primitive();N=primitive.as_expr()
  assert S.Poly(N,k,t,domain='ZZ').as_expr()==N
  q=-S.Rational(A['q'])/S.Rational(B['q'])/anchor*content
  e=[x-y-z for x,y,z in zip(A['e'],B['e'],anchor_e)]
  raw+=struct.pack('<II',B['source'],1)+item(0,N,q,e)
  literals.append(dict(source=B['source'],q=str(q),e=e,N=[[a,b,str(n)]for(a,b),n in S.Poly(N,k,t).terms()]))
  assert S.expand(-q*S.Rational(B['q'])*N-anchor**-1*S.Rational(A['q'])*weight)==0
 sh=save(path,raw)
 return dict(file=path,raw_sha256=sh,input_raw_sha256=inputsha,source_a=A['source'],pivot_word=candidate['word'],donors=[x['source']for x in others],donor_literals=literals,source_AXPY_operations=len(others),matrix_operation_applied=False,coefficient_mode='polynomial_weights_with_known_unit_anchor',independent_certificate='work/8035_polynomial_weight_independent_certificate.json')
r=json.load(open('work/8034_unit7_degree2_candidates.json'));data=json.load(open('work/8022_after_unit_batch_fresh_small_numerators.json'));bykey={(a['source'],a['word']):a for a in data['records']};checks=0
for c in r['candidates']:
 U=sum(S.Rational(q)*k**a*t**b for a,b,q in c['target_unit_N']);total=0
 assert S.expand(U-S.prod(f**e for f,e in zip(SF,c['target_known_S21_powers'])))==0
 for x in c['coefficients']:
  old=bykey[x['source'],c['word']];assert old['q']==x['q']and old['e']==x['e']and old['N']==x['actual_N']
  poly=sum(S.Rational(q)*k**a*t**b for a,b,q in x['polynomial_weight'])
  total+=poly*sum(S.Integer(n)*k**a*t**b for a,b,n in old['N']);checks+=1
 assert S.expand(total-U)==0
 x=c['coefficients'][0];N=sum(S.Integer(n)*k**a*t**b for a,b,n in x['actual_N']);assert S.expand(total+N-U)!=0
prepared=[prepare(c,'work/8035_unit7_candidate'+str(i)+'_scalars.bin.gz',r['input_raw_sha256'])for i,c in enumerate(r['candidates'])]
Path('work/8035_unit7_polynomial_candidate_scalars.json').write_text(json.dumps(prepared,indent=2)+'\n')
# A polynomial nonunit donor coefficient is allowed; only the anchor coefficient is inverted.
base='/tmp/as4-research/8035_polynomial_weights';N1=k+t;N2=S.expand((k+t+7)*(k+t)+1)
cols={10:{16:N1,256:k+11},20:{16:N2,256:t+11}}
cols[6000]={w:S.expand(cols[20][w]-(k+t+7)*cols[10][w])for w in [16,256]}
parent=base+'_root_matrix.bin.gz';ih=save(parent,matrix(cols,2))
fixture=base+'_rows.json';records=[dict(source=j,word=16,q='1',e=[0]*21,N=[[a,b,str(n)]for(a,b),n in S.Poly(cols[j][16],k,t).terms()])for j in [10,20]]
Path(fixture).write_text(json.dumps(dict(records=records,input_raw_sha256=ih)))
subprocess.run(['.venv/bin/python','work/8034_find_polynomial_weight_known_unit_combinations.py',fixture,base+'_found.json','1'],check=True,stdout=subprocess.DEVNULL)
toy=json.load(open(base+'_found.json'))['candidates'][0];assert toy['source_count']==2 and toy['target_unit_polynomial']=='1'
scalar=prepare(toy,base+'_scalar.gz',ih);fd=os.memfd_create('as4_polynomial_weights',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);prefix=base+'_native'
def run(args,fds=[]):
 q=subprocess.run(args,pass_fds=fds,capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
run(['work/8005_native',parent,scalar['file'],prefix,ih,scalar['raw_sha256'],str(scalar['source_a']),'16',f'/proc/self/fd/{fd}'],[fd])
R=json.load(open(prefix+'_report.json'));assert R['all_targets_zero'];os.lseek(fd,0,os.SEEK_SET);raw=os.read(fd,1048576);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256'];fcntl.fcntl(fd,1033,15)
run(['work/7958_codec',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_replay',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],[fd]);os.close(fd)
fd=os.memfd_create('as4_polynomial_weights_restored',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
run(['work/8006_native',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_restore',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],[fd]);os.lseek(fd,0,os.SEEK_SET);assert os.read(fd,1048576)==raw;os.close(fd)
chain=dict(projected_root_raw_sha256=ih,full_parent_raw_sha256=ih,full_parent_prefix=base+'_root',active_raw_sha256=R['output_raw_sha256'],cycles=[dict(input_raw_sha256=ih,output_raw_sha256=R['output_raw_sha256'],output_prefix=prefix,literal_trace_raw_sha256=R['trace_raw_sha256'],completed_steps=1)])
lp=base+'_ledger.json';Path(lp).write_text(json.dumps(chain));sp=importlib.util.spec_from_file_location('compiler','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);cp=base+'_circuit.gz';report=m.compile_chain(lp,cp)
run(['work/7947_verify_full_target_R_linear_circuit',parent,cp,base+'_full_R',ih,report['circuit_raw_sha256']])
# A common unapproved polynomial cannot generate any of the approved unit targets.
bad=base+'_bad.json';Path(bad).write_text(json.dumps(dict(input_raw_sha256='0'*64,records=[dict(source=10,word=16,q='1',e=[0]*21,N=[[1,0,'1'],[0,0,'7']])])))
subprocess.run(['.venv/bin/python','work/8034_find_polynomial_weight_known_unit_combinations.py',bad,base+'_bad_result.json','2'],check=True,stdout=subprocess.DEVNULL)
assert not json.load(open(base+'_bad_result.json'))['candidates']
Path('work/8035_polynomial_weight_independent_certificate.json').write_text(json.dumps(dict(status='PASS_POLYNOMIAL_WEIGHT_UNIT_SYNTHESIS_ALL_SYMPY_IDENTITIES_NATIVE_RAW_REPLAY_ACTUAL_DELETE_RESTORE_AND_FULL_R_TOY',actual_candidates=len(prepared),actual_independent_source_polynomial_identities=checks,actual_changed_weight_negatives=len(prepared),actual_minimum_source_support=min(x['source_count']for x in r['candidates']),toy_nonunit_donor_polynomial='k+tau+7',toy_anchor_coefficient_known_unit=True,toy_actual_native_output_all_targets_zero=True,toy_actual_RAW_deleted_and_literally_restored=True,toy_original_full_R_circuit_target_zero=True,unapproved_kplus7_common_factor_rejected=True,unknown_polynomial_inverse_used=False,actual_research_operation_applied=False),indent=2)+'\n')
print('POLYNOMIAL_WEIGHTS_INDEPENDENT_CONTROLS_PASS',len(prepared),checks,flush=True)
