from pathlib import Path
import json,os,struct,gzip,hashlib,subprocess,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
X=k+7;Y=t+7;N1=X*Y+1;N2=X**2;A1=1-X*Y;A2=Y**2;assert S.expand(A1*N1+A2*N2)==1
for F,point in [(A1,{k:4,t:-S.Rational(76,11)}),(A2,{k:4,t:-7})]:
 assert F.subs(point)==0 and all(f.subs(point)!=0 for f in SF)
base='/tmp/as4-research/8068_zero_aux';cases=[]
def run(args,fds=[],ok=True):
 q=subprocess.run(args,pass_fds=fds,capture_output=True,text=True);assert(q.returncode==0)==ok,(q.stdout,q.stderr);return q
def readfd(fd):
 os.lseek(fd,0,os.SEEK_SET);return os.read(fd,1048576)
for label,offrow in [('entire_auxiliary_source_zero',0),('only_auxiliary_pivot_coordinate_zero',13)]:
 prefix=base+'_'+label;cols={10:{}if not offrow else{256:offrow},20:{16:N1,256:k+11},30:{16:N2,256:t+11}}
 cols[6000]={w:S.expand(cols[10].get(w,0)+A1*cols[20].get(w,0)+A2*cols[30].get(w,0))for w in [16,256]}
 parent=prefix+'_root.bin.gz';ih=save(parent,matrix(cols,3));scalarraw=struct.pack('<IIII',0x41533456,21,0,2)+struct.pack('<II',20,1)+item(0,-A1)+struct.pack('<II',30,1)+item(0,-A2);scalar=prefix+'_scalar.gz';sh=save(scalar,scalarraw)
 run(['work/8067_native',parent,scalar,prefix+'_preview',ih,sh,'10','16'])
 old=run(['work/8004_native',parent,scalar,prefix+'_old_rejected',ih,sh,'10','16'],ok=False);assert'pivot row absent'in old.stderr
 opraw=struct.pack('<III',0x41533445,28,21)+txt(ih)+struct.pack('<I',1)+struct.pack('<II',10,2)+struct.pack('<I',20)+item(0,-A1)+struct.pack('<I',30)+item(0,-A2)+struct.pack('<I',2**32-1)+txt('protected_source_donors_only');ops=prefix+'_ops.gz';oh=save(ops,opraw)
 efd=os.memfd_create('as4_auxiliary_source_E',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/8014_raw_source_E',parent,ops,prefix+'_E',ih,oh,f'/proc/self/fd/{efd}'],[efd]);E=json.load(open(prefix+'_E_report.json'));eraw=readfd(efd);assert hashlib.sha256(eraw).hexdigest()==E['output_raw_sha256']
 oracle=prefix+'_E_oracle.gz';save(oracle,eraw);O=decode(oracle)[0]
 for w in [16,256]:assert S.expand(O[10].get(w,0)-cols[6000][w])==0
 assert S.expand(O[10][16]-1)==0
 run(['work/7978_source_E',parent,ops,f'/proc/self/fd/{efd}',prefix+'_E_V',ih,oh,E['output_raw_sha256'],'verify'],[efd]);os.close(efd)
 efd=os.memfd_create('as4_auxiliary_source_E_restored',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/7989_materialize_E_raw',parent,ops,f'/proc/self/fd/{efd}',ih,oh,E['output_raw_sha256'],prefix+'_E_W.json'],[efd]);assert readfd(efd)==eraw
 gfd=os.memfd_create('as4_auxiliary_unit_G',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/7997_raw_unit_producer',f'/proc/self/fd/{efd}',prefix+'_G',E['output_raw_sha256'],'1','32','60',f'/proc/self/fd/{gfd}'],[efd,gfd]);G=json.load(open(prefix+'_G_report.json'));assert G['all_targets_zero'];graw=readfd(gfd)
 run(['work/7986_codec',f'/proc/self/fd/{efd}',prefix+'_G_trace.bin.gz',f'/proc/self/fd/{gfd}',prefix+'_G_V',E['output_raw_sha256'],G['trace_raw_sha256'],G['output_raw_sha256'],'verify'],[efd,gfd]);os.close(gfd)
 gfd=os.memfd_create('as4_auxiliary_unit_G_restored',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/7995_materialize_trace24_RAW',f'/proc/self/fd/{efd}',prefix+'_G_trace.bin.gz',f'/proc/self/fd/{gfd}',prefix+'_G_W',E['output_raw_sha256'],G['trace_raw_sha256'],G['output_raw_sha256'],'restore'],[efd,gfd]);assert readfd(gfd)==graw;os.close(gfd);os.close(efd)
 # Direct full original R-source proof, independent of the preview or projection.
 circuit=struct.pack('<IIIII',0x41533457,31,21,3,1)+txt(ih)+struct.pack('<4I',10,20,30,6000)+struct.pack('<I',2)
 circuit+=struct.pack('<III',1,10,2)+struct.pack('<I',20)+item(0,-A1)+struct.pack('<I',30)+item(0,-A2)
 circuit+=struct.pack('<III',3,6000,1)+struct.pack('<I',10)+item(0,1)+struct.pack('<I',2**32-1)+txt('all_full_actual_targets_must_be_zero')
 cp=prefix+'_full_R.gz';ch=save(cp,circuit);run(['work/7947_verify_full_target_R_linear_circuit',parent,cp,prefix+'_original_full_R',ih,ch])
 run(['work/8066_native',parent,prefix+'_mass.json',ih]);mass=json.load(open(prefix+'_mass.json'));assert(10 in mass['actual_zero_source_keys'])==(offrow==0)
 cases.append(dict(case=label,actual_new_unit_coordinate_one=True,both_donor_coefficients_nonunits_on_S21=True,old_preview_admission_rejected=True,new_full_source_preview_passed=True,source_E_all_actual_output_and_actual_RAW_delete_restore=True,unit_G_all_actual_output_and_actual_RAW_delete_restore=True,original_full_R_target_zero=True,full_source_zero_scan_checked=True))
# Restriction to unit anchors misses this constant target; the auxiliary-source variant finds it.
fixture=base+'_numerators.json';Path(fixture).write_text(json.dumps(dict(input_raw_sha256='0'*64,records=[dict(source=j,word=16,q='1',e=[0]*21,N=[[a,b,str(n)]for(a,b),n in S.Poly(F,k,t).terms()])for j,F in [(20,N1),(30,N2)]])))
only=base+'_one_target.json';Path(only).write_text(json.dumps(dict(targets=[dict(powers=[0]*21)])))
run(['.venv/bin/python','work/8034_find_polynomial_weight_known_unit_combinations.py',fixture,base+'_old_solver.json','2',only]);assert not json.load(open(base+'_old_solver.json'))['candidates']
run(['.venv/bin/python','work/8065_find_polynomial_unit_combinations_allow_zero_auxiliary.py',fixture,base+'_new_solver.json','2',only]);found=json.load(open(base+'_new_solver.json'))['candidates'];assert len(found)==1 and found[0]['requires_zero_auxiliary_source']and found[0]['unit_anchor_source']is None
Path('work/8068_zero_auxiliary_unit_independent_certificate.json').write_text(json.dumps(dict(status='PASS_ZERO_AUXILIARY_POLYNOMIAL_UNIT_CONSTRUCTION_BOTH_ZERO_PATTERNS_NATIVE_E_G_V_ACTUAL_W_AND_ORIGINAL_FULL_R_TOYS',cases=cases,no_unknown_polynomial_inverse=True,monomial_anchor_restriction_removed_on_same_constant_target=True,actual_research_operation_applied=False),indent=2)+'\n');print('ZERO_AUXILIARY_E_THEN_UNIT_G_ALL_INDEPENDENT_CONTROLS_PASS',len(cases))
