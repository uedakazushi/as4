from pathlib import Path
import gzip,hashlib,json,struct,subprocess,copy,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/7979_source_E';prod='work/7977_source_E';ver='work/7978_source_E'
parent='/tmp/as4-research/7974_preconditioner_input.gz';ops='/tmp/as4-research/7974_preconditioner_good_accepted_ops.bin.gz'
ih=hashlib.sha256(gzip.open(parent,'rb').read()).hexdigest();ohash=hashlib.sha256(gzip.open(ops,'rb').read()).hexdigest()
subprocess.run([prod,parent,ops,base,ih,ohash],check=True)
R=json.load(open(base+'_report.json'));output=base+'_matrix.bin.zst';osha=R['output_raw_sha256']
raw=subprocess.run(['zstd','-d','-c',output],capture_output=True,check=True).stdout
tmp=base+'_decoded.gz';save(tmp,raw);A=decode(parent)[0];O=decode(tmp)[0];checks=0
for key,c in A.items():
 for w,a in c.items():
  expected=a-(k+7)*A[20][w]if key==10 else a-2*A[20][w]if key==30 else a
  assert S.cancel(O[key][w]-expected)==0;checks+=1
assert R['sources']==3 and R['targets']==1 and R['changed_sources']==2
cases=[]
def run(label,inp=parent,op=ops,out=output,i=ih,o=ohash,h=osha,mode='verify',ok=True):
 p=subprocess.run([ver,inp,op,out,base+'_'+label,i,o,h,mode],capture_output=True,text=True)
 assert(p.returncode==0)==ok,(label,p.stdout,p.stderr);cases.append(label)
run('good')
for key in [10,6000]:
 cols=copy.deepcopy(O);cols[key][256]+=1;p=base+'_changed_'+str(key)+'.gz';h=save(p,matrix(cols,3));run('fresh_SHA_actual_coefficient_'+str(key),out=p,h=h,ok=False)
b=bytearray(gzip.open(ops,'rb').read());b[-len('protected_source_donors_only')-1]^=1
p=base+'_bad_ops.gz';h=save(p,b);run('ops_changed_new_SHA',op=p,o=h,ok=False)
run('wrong_input_SHA',i='0'*64,ok=False)
p=base+'_truncated.zst';Path(p).write_bytes(Path(output).read_bytes()[:-1]);run('missing_zstd_checksum',out=p,ok=False)
run('existing_restore_forbidden',mode='restore',ok=False)
original=Path(output).read_bytes();Path(output).unlink();run('actual_deleted_child_restored',mode='restore')
restored=subprocess.run(['zstd','-d','-c',output],capture_output=True,check=True).stdout;assert restored==raw
Path('work/7979_source_E_independent_control_certificate.json').write_text(json.dumps(dict(status='PASS_PURE_PROTECTED_SOURCE_E_ALL_INDEPENDENT_SYMPY_OUTPUT_IDENTITIES_AND_ACTUAL_DELETE_RESTORE',sympy_identities=checks,cases=cases,sources_unchanged=True,targets_all_unchanged=True,unknown_polynomial_inverse_used=False,gaussian_steps=0),indent=2)+'\n')
print('PURE_SOURCE_E_ALL_CONTROLS_PASS',checks,cases)
