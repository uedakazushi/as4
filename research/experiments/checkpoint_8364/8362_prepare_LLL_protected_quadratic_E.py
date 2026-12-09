from pathlib import Path
import json,gzip,hashlib,struct,importlib
R=importlib.import_module('7953_compile_discovery_traces_to_full_R_circuit');unit=next(r for r in json.load(open('work/8357_LLL_unit_actual_candidates.json'))if r['index']==3);c=json.load(open('work/8121_sparse_source_candidate_chain.json'));sha=c['active_raw_sha256'];assert sha==unit['input_raw_sha256'];protected=set(unit['donors'])|{unit['source_a']};original=json.load(open('work/8340_quadratic_row_division_independent_certificate.json'));raw=gzip.open(original['file'],'rb').read();assert hashlib.sha256(raw).hexdigest()==original['ops_raw_sha256'];r=R.Reader(raw);assert(r.u32(),r.u32(),r.u32())==(0x41533445,28,21)and r.text()==sha;chunks={}
for _ in range(r.u32()):
 start=r.p;key=r.u32();assert r.u32()==1;assert r.u32()==178;word,value=r.item();assert word==0
 if key not in protected:chunks[key]=raw[start:r.p]
assert r.u32()==2**32-1 and r.text()=='protected_source_donors_only'and r.p==len(raw)
scores={}
for i in range(4):
 for line in Path(f'work/8344_cost_batch{i}_scores.jsonl').read_text().splitlines():
  a=json.loads(line);assert a['source']not in scores;scores[a['source']]=a
NN=c['cycles'][-1]['output_unknown_numerator_terms'];RAW=c['cycles'][-1]['output_RAW_bytes'];outNN=NN+sum(scores[key]['E_NN']-scores[key]['before_NN']for key in chunks);outRAW=RAW+sum(scores[key]['E_RAW_bytes']-scores[key]['before_RAW_bytes']for key in chunks);assert outRAW<2*1024**3 and outNN<60000000
b=struct.pack('<III',0x41533445,28,21)+R.text(sha)+struct.pack('<I',len(chunks))+b''.join(chunks[key]for key in sorted(chunks))+struct.pack('<I',2**32-1)+R.text('protected_source_donors_only');prefix='work/8362_LLL_protected_quadratic_E';Path(prefix+'_accepted_ops.bin.gz').write_bytes(gzip.compress(b,mtime=0));h=hashlib.sha256(b).hexdigest()
j=dict(status='PASS_EXACT_LITERAL_PROTECTED_E_SUBSET_AND_FULL_PREIMAGE_NN_RAW_COST_FUTURE_GG_CHECK_PENDING',input_raw_sha256=sha,accepted_sources=len(chunks),source_destination_operations=len(chunks),source_AXPY_summands=len(chunks),accepted_ops_raw_sha256=h,input_NN=NN,input_RAW_bytes=RAW,predicted_output_NN=outNN,predicted_output_RAW_bytes=outRAW,protected_unit_sources=sorted(protected),all_unit_construction_sources_unchanged_by_E=True,source_E_carrier=178,current_full_GG_baseline='work/8357_LLL_unit_G10_count_outcome.json',future_unit_candidate_file='work/8357_LLL_unit_actual_candidates.json',future_unit_index=3,original_R_scalar_proof='work/8340_quadratic_row_division_independent_certificate.json',future_GG_cost_not_yet_measured=True,actual_matrix_operation_applied=False)
for suffix in ['_report.json','_independent_certificate.json']:Path(prefix+suffix).write_text(json.dumps(j,indent=2)+'\n')
Path(prefix+'_unit_selection.txt').write_text(''.join(f'{key} {unit["pivot_word"]}\n'for key in unit['donors']))
print('LLL_PROTECTED_E_SUBSET_READY',len(chunks),outNN,outRAW,flush=True)
