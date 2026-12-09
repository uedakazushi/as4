"""Transport the old G27 source-fill covector through the actual E28.
This covector is only a source-shear heuristic, never a remaining actual row.
"""
from pathlib import Path
import importlib,json,gzip,hashlib
m=importlib.import_module('8218_univariate_quotient_lift');reader=importlib.import_module('7953_compile_discovery_traces_to_full_R_circuit')
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));last=c['cycles'][-1];assert last['status'].startswith('PASS_SELECTED_SOURCE_POOL_COMPRESSED_SOURCE_E_')and last['literal_trace_version']==28
parent=json.load(open('work/8287_after9_actual_source_multipliers.json'));candidate=json.load(open('work/8288_after9_binned_division_candidates.json'));preview=json.load(open('work/8288_after9_binned_preview_report.json'));assert parent['output_raw_sha256']==last['input_raw_sha256']==candidate['input_raw_sha256']==preview['input_raw_sha256'];assert c['active_raw_sha256']==last['output_raw_sha256'];assert last['literal_trace_raw_sha256']==preview['accepted_ops_raw_sha256'];assert preview['input_ops_raw_sha256']==candidate['ops_raw_sha256']
raw=gzip.open(last['literal_trace_file'],'rb').read();assert hashlib.sha256(raw).hexdigest()==last['literal_trace_raw_sha256'];r=reader.Reader(raw);assert r.u32()==0x41533445 and r.u32()==28 and r.u32()==21 and r.text()==last['input_raw_sha256'];accepted={}
for _ in range(r.u32()):
 key=r.u32();donors=[]
 for _ in range(r.u32()):
  donor=r.u32();word,value=r.item();assert word==0;donors.append(donor)
 accepted[key]=donors
assert r.u32()==2**32-1 and r.text()=='protected_source_donors_only'and r.p==len(raw);by={a['source']:a for a in parent['records']};operations={op['destination']:op for op in candidate['operations']};records=[]
for key,a in by.items():
 P=m.poly(a['N'])
 if key in accepted:
  op=operations[key];assert sorted(accepted[key])==sorted(b['source']for b in op['donors'])
  for b in op['donors']:P-=m.poly(b['polynomial_coefficient'])*m.poly(by[b['source']]['N'])
  assert P==m.poly(op['remainder_N'])
 records.append(dict(a,N=m.terms(P)))
result=dict(status='CANDIDATE_EXACT_TRANSPORTED_G27_FILL_COVECTOR_NOT_AN_ACTUAL_REMAINING_ROW',input_parent_raw_sha256=parent['input_parent_raw_sha256'],output_raw_sha256=last['output_raw_sha256'],literal_trace_raw_sha256=last['literal_trace_raw_sha256'],G27_parent_trace_raw_sha256=parent['literal_trace_raw_sha256'],transported_E_trace=last['literal_trace_file'],records=records,actual_all_input_output_E_verified_by=last['literal_replay_certificate'],use='Heuristic QQ source-division weights only; actual whole-source preview and P/V/W still required')
Path('work/8300_after_E_G27_covector.json').write_text(json.dumps(result,indent=2)+'\n');print('SOURCE_FILL_COVECTOR_TRANSPORT',len(records),len(accepted))
