from pathlib import Path
import json,gzip,hashlib
c=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));first=json.load(open(c['first_direct_unit_pivot_certificate']));initial=json.load(open(c['initial_batch10_certificate']));assert first['input_raw_sha256']==c['original_root_raw_sha256'] and initial['input_raw_sha256']==first['output_raw_sha256'];assert initial['output_sources']==837 and initial['targets']==3;current=initial['output_raw_sha256'];ns=837;gauss=11;axpy=0;rows=initial['output_rows'];ZZ=first['all_actual_Gaussian_integer_cell_identities']+initial['all_changed_cell_ZZ_identities'];rowZZ=0
ops=[]
for op in c['cycles']:ops.append(('Gauss',op))
for op in c.get('row_projection_operations',[]):ops.append(('row_projection',op))
ordered=[];traces=0
while ops:
 matches=[i for i,(kind,o)in enumerate(ops)if o['input_raw_sha256']==current];assert len(matches)==1,('unique next operation',current,matches)
 kind,o=ops.pop(matches[0]);v=json.load(open(o['literal_replay_certificate']));assert v['status'].startswith('PASS_INDEPENDENT_LITERAL_S21_TRACE_') and v['input_raw_sha256']==current and v['output_raw_sha256']==o['output_raw_sha256'] and v['literal_trace_raw_sha256']==o['literal_trace_raw_sha256'] and v['targets']==3 and v['all_three_full_SHA_and_strict_EOF_CRC'];assert v['output_rows']==o['output_rows']
 trace=Path(o['output_prefix']+'_trace.bin.gz');h=hashlib.sha256()
 with gzip.open(trace,'rb')as f:
  while b:=f.read(1024*1024):h.update(b)
 assert h.hexdigest()==o['literal_trace_raw_sha256'];traces+=1
 if kind=='Gauss':
  assert v['completed_steps']==o['completed_steps'];gauss+=o['completed_steps'];ns-=o['completed_steps'];axpy+=o.get('source_axpy_operations',0);ZZ+=v['all_changed_cell_ZZ_identities']
 else:
  assert v['input_sources']==ns and v['Gauss_pivots_added']==0 and v['removed_rows']==o['removed_rows'];assert rows-v['output_rows']==o['removed_rows'];rowZZ+=v['actual_row_integer_identities'];w=json.load(open(o['literal_restore_certificate']));assert w['mode']=='restore' and w['output_raw_sha256']==o['output_raw_sha256'] and w['actual_row_integer_identities']==v['actual_row_integer_identities']
 assert v['output_sources']==ns and ns==848-gauss;rows=v['output_rows'];current=v['output_raw_sha256'];ordered.append(dict(kind=kind,input_raw_sha256=o['input_raw_sha256'],output_raw_sha256=current,proof=o['literal_replay_certificate'],sources=ns,rows=rows,Gauss_total=gauss))
assert current==c['active_raw_sha256'] and gauss==c['completed_unit_pivots_from_original_PL_root'] and axpy==c['source_AXPY_operations_completed'];assert json.load(open(c['active_literal_replay_certificate']))['output_raw_sha256']==current
Path('work/7889_mixed_S21_operation_chain_audit.json').write_text(json.dumps(dict(status='PASS_HASH_LINKED_MIXED_GAUSS_AND_ROW_PROJECTION_CHAIN_METADATA_AND_ALL_RETAINED_LITERAL_TRACE_BYTES',ordered_operations=ordered,completed_unit_Gauss_pivots=gauss,source_AXPY_operations=axpy,row_projection_operations=len(c.get('row_projection_operations',[])),all_Gauss_and_source_AXPY_changed_ZZ_identities=ZZ,all_row_projection_ZZ_identities=rowZZ,retained_literal_traces_full_RAW_hash_checked=traces,active_sources=ns,active_rows=rows,active_raw_sha256=current,scope='Composes existing actual-input/output proofs by exact hash links. This audit checks metadata and literal trace storage, and does not replace any arithmetic verifier or assert target membership.'),indent=2)+'\n');print('MIXED_CHAIN_AUDIT_PASS',gauss,ns,rows,ZZ,rowZZ)
