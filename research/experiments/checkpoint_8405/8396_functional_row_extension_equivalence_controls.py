"""A derived extra coordinate turns a split-column projection into old G27.
Only toy images are extended here. No new large-image kernel is authorized by this test.
"""
from pathlib import Path
exec(Path('work/8388_split_column_functional_count_controls.py').read_text().split('for case,scale')[0])
a=2*t+3;b=5*t+7;h=k+1;D={16:5+b*h,64:-2-a*h,256:k*t+7};B={16:k+t+1,64:k*k+2*t+3,256:k*k*t+11};C={16:k*k+t*t+5,64:k*t+13,256:k+t+17};lam=k+t
cols={10:D,20:B,30:C,282:{},6000:{w:S.expand(2*D[w]+lam*B[w])for w in D}}
def phi(col):return S.expand(a*col.get(16,0)+b*col.get(64,0))
assert phi(D)==1
raw,_,_=canonical_matrix(cols,4);root='work/8396_original_input.gz';ih=save(root,raw);extended={key:{**col,**({0:phi(col)}if phi(col)!=0 else{})}for key,col in cols.items()};raw,_,_=canonical_matrix(extended,4);aug='work/8396_augmented_input.gz';ah=save(aug,raw)
scalars=struct.pack('<IIIIII',0x41533456,21,0,1,282,1)+item(0,1);sf='work/8396_zero_donor.gz';sh=save(sf,scalars)
def run(args,fds=(),okay=True):
 q=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(q.returncode==0)==okay,(args,q.stdout,q.stderr);return q
fd=os.memfd_create('as4_derived_row_oldG_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);prefix='work/8396_oldG';run(['work/8328_plain_zero_aux_compound',aug,sf,prefix,ah,sh,'10','0',f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(prefix+'_report.json'));output=os.pread(fd,os.fstat(fd).st_size,0);run(['work/8328_zero_aux_trace27_replay',aug,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_V',ah,P['trace_raw_sha256'],P['output_raw_sha256'],'verify'],[fd]);os.close(fd)
fd=os.memfd_create('as4_derived_row_control_fresh_W',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);run(['work/8328_zero_aux_trace27_RAW_restore',aug,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_W',ah,P['trace_raw_sha256'],P['output_raw_sha256'],'restore'],[fd]);assert os.pread(fd,len(output),0)==output;os.close(fd)
expected={key:{w:S.expand(col.get(w,0)-phi(col)*D.get(w,0))for w in D}for key,col in cols.items()if key!=10};eraw,enn,ers=canonical_matrix(expected,3);assert eraw==output and 0 not in ers
fr=struct.pack('<IIII',0x41533456,21,0,2)+struct.pack('<II',0,1)+item(16,a)+struct.pack('<II',1,1)+item(64,b);ff='work/8396_functional.gz';fh=save(ff,fr);empty='work/8393_empty_source_donors.bin.gz';eh=hashlib.sha256(gzip.open(empty,'rb').read()).hexdigest();fd=os.memfd_create('as4_functional_comparison_empty',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);run(['work/8387_native',root,empty,ff,'work/8396_direct_count',ih,eh,fh,'10',f'/proc/self/fd/{fd}'],[fd]);assert os.fstat(fd).st_size==0;os.close(fd);F=json.load(open('work/8396_direct_count_report.json'));assert F['output_raw_sha256']==P['output_raw_sha256']and F['output_RAW_bytes']==P['output_raw_bytes']and F['output_NN']==P['output_unknown_numerator_terms']
# Source/target circuit ignores the injective coordinate extension and certifies original coordinates.
def circuit(bad_target=False):
 raw=struct.pack('<IIIII',0x41533457,31,21,4,1)+txt(ih)+struct.pack('<5I',*cols)+struct.pack('<I',3)
 raw+=struct.pack('<IIII',1,10,1,282)+item(0,1)
 weights={key:phi(col)+(1 if bad_target and key==6000 else 0)for key,col in cols.items()if key!=10 and phi(col)+(1 if bad_target and key==6000 else 0)!=0}
 raw+=struct.pack('<III',2,10,len(weights))
 for key,mu in weights.items():raw+=struct.pack('<I',key)+canonical_item(0,mu)[0]
 raw+=struct.pack('<IIII',3,6000,1,20)+item(0,lam)+struct.pack('<I',2**32-1)+txt('all_full_actual_targets_must_be_zero');return raw
for bad in [False,True]:
 path='work/8396_original_full_R_'+str(bad)+'.gz';ch=save(path,circuit(bad));run(['work/7947_verify_full_target_R_linear_circuit',root,path,'work/8396_full_R_'+str(bad),ih,ch],okay=not bad)
Path('work/8396_row_extension_old_G_equivalence_certificate.json').write_text(json.dumps(dict(status='PASS_FUNCTIONAL_PROJECTION_EQUALS_DERIVED_ROW_EXTENSION_OLD_G27_FULL_ACTUAL_P_V_DELETE_FRESH_W_AND_ORIGINAL_R_CIRCUIT',synthetic_word=0,original_rows_retained=True,both_functional_coefficients_nonunits=True,functional_count_and_augmented_oldG_all_RAW_bytes_identical=True,old_G_all_actual_source_target_outputs_independently_Sympy_checked=True,actual_oldG_child_closed_before_fresh_W=True,unchanged_original_full_R_checker_target_zero=True,wrong_target_derived_coordinate_detected_by_original_full_R_checker=True,actual_large_row_extension_not_applied=True),indent=2)+'\n');print('DERIVED_ROW_EXTENSION_OLD_G_ALL_CONTROLS_PASS',flush=True)
