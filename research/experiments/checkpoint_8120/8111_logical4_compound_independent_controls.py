from pathlib import Path
import os,json,gzip,hashlib,sys,importlib,subprocess
sys.path.insert(0,'work');cache=importlib.import_module('8111_complete_source_compressed_loader_logical4')
def run(args,fds=()):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert p.returncode==0,(args,p.stdout,p.stderr);return p

def read_reference(prefix):
 for ext in ['_matrix.bin.zst','_matrix.bin.gz']:
  p=Path(prefix+ext)
  if p.exists():
   if p.read_bytes()[:2]==b'\x1f\x8b':return gzip.open(p,'rb').read()
   return subprocess.check_output(['zstd','-q','-d','-c',str(p)])
 raise AssertionError('reference output missing')

def decoded(fd):
 with cache.alias(fd)as p:return subprocess.check_output(['zstd','-q','-f','-d','-c',p],pass_fds=[fd])
old='/tmp/as4-research/7959_codec_multi_source_v2';cases=[]
for count in [1,2,3]:
 parent=old+('_input.gz'if count==2 else'_extra'+str(count)+'_input.gz');scalar=old+('_donors.gz'if count==2 else'_extra'+str(count)+'_scalars.gz');reference=old if count==2 else old+'_extra'+str(count);R=json.load(open(reference+'_report.json'));refraw=read_reference(reference);sh=hashlib.sha256(gzip.open(scalar,'rb').read()).hexdigest();ih=R['input_raw_sha256']
 forecast='/tmp/as4-research/8111_count_only_control'+str(count);fd=os.memfd_create('as4_count_only_no_matrix',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/8105_count_only_compound_Gauss_forecast',parent,scalar,forecast,ih,sh,'10','16',f'/proc/self/fd/{fd}'],[fd]);assert os.fstat(fd).st_size==0;os.close(fd)
 F=json.load(open(forecast+'_report.json'));assert(F['output_raw_sha256'],F['trace_raw_sha256'],F['output_raw_bytes'],F['output_unknown_numerator_terms'])==(R['output_raw_sha256'],R['trace_raw_sha256'],len(refraw),R['output_unknown_numerator_terms'])
 prefix='/tmp/as4-research/8111_bounded_compressed_control'+str(count);fd=cache.new_cache();run(['work/8111_bounded_compressed_compound_Gauss_logical4',parent,scalar,prefix,ih,sh,'10','16',f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(prefix+'_report.json'));assert(P['output_raw_sha256'],P['trace_raw_sha256'])==(R['output_raw_sha256'],R['trace_raw_sha256'])and decoded(fd)==refraw;cache.seal_and_check(fd,P['output_raw_sha256'],P['output_raw_bytes'],'work/8111_control'+str(count)+'_seal')
 with cache.alias(fd)as out:run(['work/7958_codec',parent,prefix+'_trace.bin.gz',out,prefix+'_V',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'verify'],[fd])
 os.close(fd);fd=cache.new_cache();run(['work/8111_materialize_trace27_compressed_logical4',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_W',ih,P['trace_raw_sha256'],P['output_raw_sha256'],'restore'],[fd]);assert decoded(fd)==refraw;os.close(fd)
 cases.append(dict(donors=count,forecast_stores_zero_matrix_bytes=True,exact_full_canonical_RAW_size_NN_SHA_trace_equal_reference=True,bounded_compound_all_actual_matrix_and_trace_RAW_equal_reference=True,native_all_actual_ZZ_V_and_actual_child_delete_fresh_W=True))
Path('work/8111_logical4_compound_controls.json').write_text(json.dumps(dict(status='PASS_COUNT_ONLY_FULL_SOURCE_FORECAST_AND_480SEC_COMPRESSED_COMPOUND_BYTE_EXACT_REFERENCE_FULL_NATIVE_V_ACTUAL_DELETE_W',cases=cases,count_only_forecast_never_an_actual_output_or_equivalence_proof=True,actual_large_forecast_not_yet_run=True),indent=2)+'\n');print('COUNT_ONLY_FORECAST_AND_BOUNDED_COMPOUND_CONTROLS_PASS',cases)
