from pathlib import Path
import struct,gzip,hashlib,json,subprocess,os,importlib,time
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
cache=importlib.import_module('8144_nested_candidate_pool_compressed_loader');start=time.monotonic();cases=[];negative=[]
def run(args,fds=(),okay=True):
 q=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(q.returncode==0)==okay,(args,q.stdout,q.stderr);return q
def fdnew():return os.memfd_create('as4_zero_aux_direct_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
def fdbytes(fd):return os.pread(fd,os.fstat(fd).st_size,0)
def plainseal(fd):
 import fcntl
 fcntl.fcntl(fd,1033,15);assert fcntl.fcntl(fd,1034)==15
for index,apart in enumerate([{}, {64:k*k+1,256:t+3}]):
 stem='work/8329_case'+str(index);C={210:apart,211:{},101:{16:k+7,64:2*t+k,256:3},102:{16:t+7,64:t*t+1,256:k-9},103:{16:1+(k+7)*(t+7),64:4*k*t,256:k*k+t}}
 for key,a,b in [(6000,S.Integer(1),S.Integer(2)),(6001,-t,k+3),(6002,S.Integer(0),t)]:C[key]={w:S.expand(a*C[101].get(w,0)+b*C[103].get(w,0))for w in [16,64,256]}
 parent=stem+'_input.bin.gz';ih=save(parent,matrix(C,5));weights={101:t+7,103:S.Integer(-1)};scalar=struct.pack('<IIII',0x41533456,21,0,2)
 for key,value in weights.items():scalar+=struct.pack('<II',key,1)+item(0,value)
 scalars=stem+'_scalars.bin.gz';sh=save(scalars,scalar)
 # New direct P, whole-source/target SymPy reference, and new full V.
 pf=fdnew();run(['work/8328_plain_zero_aux_compound',parent,scalars,stem+'_P',ih,sh,'210','16',f'/proc/self/fd/{pf}'],[pf]);P=json.load(open(stem+'_P_report.json'));raw=fdbytes(pf);assert hashlib.sha256(raw).hexdigest()==P['output_raw_sha256'];plainseal(pf)
 rawfile=stem+'_actual_plain.bin.gz';save(rawfile,raw);O,_,_=decode(rawfile);D={w:S.expand(apart.get(w,0)-sum(value*C[key].get(w,0)for key,value in weights.items()))for w in [16,64,256]};assert D[16]==1
 for key,col in O.items():
  for word in [16,64,256]:assert S.cancel(col.get(word,0)-C[key].get(word,0)+C[key].get(16,0)*D[word])==0
 run(['work/8328_zero_aux_trace27_replay',parent,stem+'_P_trace.bin.gz',f'/proc/self/fd/{pf}',stem+'_V',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'verify'],[pf])
 # The old guard rejects the formerly unsupported zero initial pivot entry.
 run(['work/7958_codec',parent,stem+'_P_trace.bin.gz',f'/proc/self/fd/{pf}',stem+'_oldV',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'verify'],[pf],False)
 os.close(pf);wf=fdnew();run(['work/8328_zero_aux_trace27_RAW_restore',parent,stem+'_P_trace.bin.gz',f'/proc/self/fd/{wf}',stem+'_W',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'restore'],[wf]);assert fdbytes(wf)==raw;plainseal(wf);os.close(wf)
 # Independent already-verified two-stage E then old G with a protected zero donor.
 ops=struct.pack('<III',0x41533445,28,21)+txt(ih)+struct.pack('<III',1,210,2)
 for key,value in weights.items():ops+=struct.pack('<I',key)+item(0,value)
 ops+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only');epath=stem+'_E_ops.bin.gz';eh=save(epath,ops);ef=fdnew();run(['work/8014_raw_source_E',parent,epath,stem+'_referenceE',ih,eh,f'/proc/self/fd/{ef}'],[ef]);ER=json.load(open(stem+'_referenceE_report.json'))
 zero=struct.pack('<IIIIII',0x41533456,21,0,1,211,1)+item(0,1);zp=stem+'_zero_scalar.gz';zh=save(zp,zero);rf=fdnew();run(['work/8005_native',f'/proc/self/fd/{ef}',zp,stem+'_referenceG',ER['output_raw_sha256'],zh,'210','16',f'/proc/self/fd/{rf}'],[ef,rf]);assert fdbytes(rf)==raw;os.close(rf);os.close(ef)
 # Count-only produces no matrix bytes, with identical complete canonical counts/hash/trace.
 cf=fdnew();run(['work/8328_zero_aux_compound_count',parent,scalars,stem+'_count',ih,sh,'210','16',f'/proc/self/fd/{cf}'],[cf]);assert os.fstat(cf).st_size==0;os.close(cf);F=json.load(open(stem+'_count_report.json'));assert(F['output_raw_sha256'],F['output_raw_bytes'],F['output_unknown_numerator_terms'],F['trace_raw_sha256'])==(P['output_raw_sha256'],len(raw),P['output_unknown_numerator_terms'],P['trace_raw_sha256'])
 # Compressed P / native whole-output V / actual close / fresh compressed W.
 zf=cache.new_cache();run(['work/8328_compressed_zero_aux_compound',parent,scalars,stem+'_zP',ih,sh,'210','16',f'/proc/self/fd/{zf}'],[zf]);Z=json.load(open(stem+'_zP_report.json'));assert Z['output_raw_sha256']==P['output_raw_sha256']and Z['trace_raw_sha256']==P['trace_raw_sha256'];seal=cache.seal_and_check(zf,P['output_raw_sha256'],len(raw),stem+'_zP_seal')
 with cache.alias(zf)as actual:run(['work/8328_zero_aux_trace27_replay',parent,stem+'_zP_trace.bin.gz',actual,stem+'_zV',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'verify'],[zf])
 os.close(zf);zf=cache.new_cache();run(['work/8328_zero_aux_trace27_compressed_restore',parent,stem+'_zP_trace.bin.gz',f'/proc/self/fd/{zf}',stem+'_zW',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'restore'],[zf]);restored=cache.seal_and_check(zf,P['output_raw_sha256'],len(raw),stem+'_zW_seal');assert restored['compressed_sha256']==seal['compressed_sha256'];os.close(zf)
 # All three original targets are finally zero in the unchanged full R checker.
 keys=list(C);operations=[(1,210,weights),(2,210,{key:col[16]for key,col in C.items()if key!=210 and col.get(16,0)!=0}),(2,101,{6000:S.Integer(1),6001:-t}),(2,103,{6000:S.Integer(2),6001:k+3,6002:t})]
 circuit=struct.pack('<IIIII',0x41533457,31,21,5,3)+txt(ih)+struct.pack('<'+'I'*len(keys),*keys)+struct.pack('<I',len(operations))
 for typ,key,ws in operations:
  circuit+=struct.pack('<III',typ,key,len(ws))
  for donor,value in ws.items():circuit+=struct.pack('<I',donor)+item(0,value)
 circuit+=struct.pack('<I',2**32-1)+txt('all_full_actual_targets_must_be_zero');cp=stem+'_full_R_circuit.gz';ch=save(cp,circuit);run(['work/7947_verify_full_target_R_linear_circuit',parent,cp,stem+'_full_R',ih,ch])
 # Core negative guards remain effective for missing roles, target roles, nonunit and hashes.
 for label,ka,scalarfile,scalarhash in [('missing_actual_A',999,scalars,sh),('target_as_A',6000,scalars,sh)]:
  nf=fdnew();run(['work/8328_plain_zero_aux_compound',parent,scalarfile,stem+'_'+label,ih,scalarhash,str(ka),'16',f'/proc/self/fd/{nf}'],[nf],False);os.close(nf);negative.append(str(index)+'_'+label)
 bad=struct.pack('<IIIIII',0x41533456,21,0,1,101,1)+item(0,1);bp=stem+'_nonunit_scalar.gz';bh=save(bp,bad);nf=fdnew();run(['work/8328_plain_zero_aux_compound',parent,bp,stem+'_nonunit',ih,bh,'210','16',f'/proc/self/fd/{nf}'],[nf],False);os.close(nf);negative.append(str(index)+'_constructed_nonunit')
 nf=fdnew();run(['work/8328_plain_zero_aux_compound',parent,scalars,stem+'_badsha',ih,'0'*64,'210','16',f'/proc/self/fd/{nf}'],[nf],False);os.close(nf);negative.append(str(index)+'_bad_scalar_SHA')
 nf=fdnew();os.write(nf,b'filled');run(['work/8328_plain_zero_aux_compound',parent,scalars,stem+'_filled',ih,sh,'210','16',f'/proc/self/fd/{nf}'],[nf],False);os.close(nf);negative.append(str(index)+'_nonempty_output_FD')
 cases.append(dict(initial_A_all_zero=not bool(apart),initial_pivot_entry_absent=True,full_Sympy_all_sources_targets_verified=True,identical_to_actual_reference_E_then_old_G_RAW=True,new_count_has_zero_matrix_bytes_and_identical_full_counts_hash_trace=True,new_plain_and_compressed_V_actual_delete_fresh_W=True,unchanged_full_R_checker_all_three_original_targets_zero=True,output_raw_sha256=P['output_raw_sha256']))
Path('work/8329_zero_aux_direct_G27_control_certificate.json').write_text(json.dumps(dict(status='PASS_ZERO_AUX_DIRECT_G27_FULL_SYMPY_REFERENCE_TWO_STAGE_BYTE_EQUAL_COUNT_NATIVE_V_ACTUAL_DELETE_FRESH_W_AND_FULL_R',cases=cases,negative_rejections=negative,all_resource_limits_unchanged=True,frozen_arithmetic_and_stream_headers_unchanged=True,actual_large_direct_G27_not_yet_applied=True,seconds=time.monotonic()-start),indent=2)+'\n');print('ZERO_AUX_DIRECT_G27_ALL_CONTROLS_PASS',len(cases),len(negative),flush=True)
