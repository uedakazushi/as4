from pathlib import Path
import json,struct,gzip,hashlib,subprocess,os
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));d=json.load(open('work/8390_current_functional_sources_report.json'));f=json.load(open('work/8386_split_column_functional_certificate.json'));assert c['active_raw_sha256']==d['input_raw_sha256'] and d['best_source']==1464
old={r['word']:r for r in json.load(open('work/8385_transposed_source1464.json'))['mapping']}
for r in d['selected_actual_components']:
 a=old[r['word']];assert(r['q'],r['e'],r['N'])==(a['q'],a['e'],a['N'])
assert len(d['selected_actual_components'])==3
raw=struct.pack('<IIII',0x41533456,21,0,0);path='work/8393_empty_source_donors.bin.gz';Path(path).write_bytes(gzip.compress(raw,mtime=0));sha=hashlib.sha256(raw).hexdigest()
# Empty donor context is allowed; source itself is already unimodular.
p='work/8388_unit_one_good_source_and_unit_witness.bin.gz';ih=json.load(open('work/8388_unit_one_good_report.json'))['source_unit_witness_raw_sha256'];ff='work/8388_unit_one_functional.gz';fh=hashlib.sha256(gzip.open(ff,'rb').read()).hexdigest();fd=os.memfd_create('as4_empty_donor_functional_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
r=subprocess.run(['work/8387_native',p,path,ff,'work/8393_empty_donor_control',ih,sha,fh,'10',f'/proc/self/fd/{fd}'],pass_fds=[fd],capture_output=True,text=True);assert r.returncode==0,(r.stdout,r.stderr);assert os.fstat(fd).st_size==0;os.close(fd)
report=json.load(open('work/8393_empty_donor_control_report.json'));assert report['source_AXPY_summands']==0 and report['output_source_count']==0 and report['output_NN']==1
out=dict(status='PASS_CURRENT_FULL_INPUT_HASH_SCANNED_SOURCE1464_THREE_ACTUAL_COMPONENTS_IDENTICAL_TO_INDEPENDENT_EXACT_TAU_IDENTITY_AND_EMPTY_DONOR_CONTROL',input_raw_sha256=c['active_raw_sha256'],source=1464,source_NN=54293,functional_file=f['functional_file'],functional_raw_sha256=f['functional_raw_sha256'],source_donor_file=path,source_donor_raw_sha256=sha,source_AXPY_summands=0,target_unit='tau',current_actual_components_equal_independently_verified_records=True,actual_module_operation_applied=False)
Path('work/8393_current_functional_binding_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('CURRENT_SOURCE1464_FUNCTIONAL_TAU_ACTUAL_BINDING_AND_EMPTY_DONOR_CONTROL_PASS')
