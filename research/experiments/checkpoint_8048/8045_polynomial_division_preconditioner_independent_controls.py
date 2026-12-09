from pathlib import Path
import json,gzip,hashlib,subprocess,os,importlib.util,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
r=json.load(open('work/8044_polynomial_division_source_candidates.json'));trace=json.load(open('work/8041_pending_unit8_source_multiplier_polynomials.json'));bykey={x['source']:x for x in trace['records']}
def P(terms):return S.Poly.from_dict({(int(a),int(b)):S.Rational(q)for a,b,q in terms},(k,t),domain='QQ')
dest={x['destination']for x in r['operations']};donors={b['source']for x in r['operations']for b in x['donors']};assert not(dest&donors)
checks=0;nonconstant=0;zero=0
for op in r['operations']:
 A=bykey[op['destination']];assert A['N']==op['original_N'];total=P(op['remainder_N'])
 for donor in op['donors']:
  B=bykey[donor['source']];Q=P(donor['polynomial_coefficient']);total+=Q*P(B['N']);l=donor['literal_scalar']
  assert all(int(e)==int(a)-int(b)for e,a,b in zip(l['e'],A['e'],B['e']))
  assert S.Rational(l['q'])*P(l['N'])==S.Rational(A['q'])/S.Rational(B['q'])*Q
  checks+=1;nonconstant+=Q.total_degree()>0
 assert total==P(A['N'])
 assert total+S.Poly(1,k,t)!=P(A['N'])
 zero+=P(op['remainder_N']).is_zero
# Native actual source operations with a nonconstant quotient and a nonzero remainder.
base='/tmp/as4-research/8045_division_E';N1=k+t;Q=k+t+7;N2=S.expand(Q*N1+1);cols={10:{256:2-N2},20:{256:3-N1},6000:{256:k+t+2}}
parent=base+'_input.gz';sha=save(parent,matrix(cols,2));raw=struct.pack('<III',0x41533445,28,21)+txt(sha)+struct.pack('<I',1)+struct.pack('<II',10,1)+struct.pack('<I',20)+item(0,Q)+struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
ops=base+'_ops.gz';oh=save(ops,raw)
def run(args,fds=[]):
 q=subprocess.run(args,pass_fds=fds,capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
run(['work/7972_preview_protected_source_preconditioner',parent,ops,base+'_preview',sha,oh])
preview=json.load(open(base+'_preview_report.json'));assert preview['accepted_sources']==1
fd=os.memfd_create('as4_division_E',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
run(['work/8014_raw_source_E',parent,ops,base,sha,oh,f'/proc/self/fd/{fd}'],[fd]);R=json.load(open(base+'_report.json'))
os.lseek(fd,0,os.SEEK_SET);out=os.read(fd,1048576);assert hashlib.sha256(out).hexdigest()==R['output_raw_sha256'];physical=base+'_oracle.gz';save(physical,out);O=decode(physical)[0]
assert S.expand(O[10][256]-(1-3*Q))==0 and S.expand(O[20][256]-cols[20][256])==0 and S.expand(O[6000][256]-cols[6000][256])==0
run(['work/7978_source_E',parent,ops,f'/proc/self/fd/{fd}',base+'_verify',sha,oh,R['output_raw_sha256'],'verify'],[fd]);os.close(fd)
fd=os.memfd_create('as4_division_E_restore',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
run(['work/7989_materialize_E_raw',parent,ops,f'/proc/self/fd/{fd}',sha,oh,R['output_raw_sha256'],base+'_restore.json'],[fd]);os.lseek(fd,0,os.SEEK_SET);assert os.read(fd,1048576)==out;os.close(fd)
Path('work/8045_polynomial_division_preconditioner_independent_certificate.json').write_text(json.dumps(dict(status='PASS_POLYNOMIAL_DIVISION_ALL_INDEPENDENT_SYMPY_REMAINDER_AND_LITERAL_SCALAR_IDENTITIES_NATIVE_SOURCE_E_AND_ACTUAL_RAW_DELETE_RESTORE',actual_candidate_operations=len(r['operations']),actual_donor_polynomial_identities=checks,actual_nonconstant_quotients=int(nonconstant),actual_zero_remainders=int(zero),protected_source_roles_checked=True,toy_nonzero_polynomial_remainder=True,toy_nonunit_quotient='k+tau+7',toy_actual_all_source_and_target_output_and_target_unchanged=True,toy_actual_RAW_deleted_and_literally_restored=True,actual_input_raw_sha256=r['input_raw_sha256'],actual_matrix_operation_applied=False),indent=2)+'\n')
print('POLYNOMIAL_DIVISION_PRECONDITIONER_INDEPENDENT_PASS',len(r['operations']),checks,nonconstant,zero)
