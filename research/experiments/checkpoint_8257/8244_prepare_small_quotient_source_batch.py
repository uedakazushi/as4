from pathlib import Path
import json,gzip,hashlib,struct,sys
def parse(raw):
 at=0
 def u32():
  nonlocal at
  assert at+4<=len(raw);v=struct.unpack_from('<I',raw,at)[0];at+=4;return v
 def txt():
  nonlocal at
  n=u32();v=raw[at:at+n];assert len(v)==n;at+=n;return v.decode()
 assert[u32()for _ in range(3)]==[0x41533445,28,21];parent=txt();ops={};donors=set()
 for _ in range(u32()):
  start=at;key=u32();n=u32();assert key not in ops and 1<=n<=128
  for _ in range(n):
   donor=u32();donors.add(donor);assert struct.unpack_from('<Q',raw,at)[0]==0;at+=8;txt();at+=168
   for _ in range(u32()):u32();txt()
  ops[key]=raw[start:at]
 assert u32()==2**32-1 and txt()=='protected_source_donors_only'and at==len(raw)
 assert not(set(ops)&donors)
 return parent,ops,donors
def text(s):
 b=s.encode();return struct.pack('<I',len(b))+b
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));original=json.load(open('work/8238_quotient_row_independent_certificate.json'))
assert original['status'].startswith('PASS_')
raw=gzip.open(original['file'],'rb').read();assert hashlib.sha256(raw).hexdigest()==original['ops_raw_sha256'];parent,ops,donors=parse(raw);assert parent==original['input_raw_sha256']
previous=set()
assert c['cycles'][12]['output_raw_sha256']==parent
for cycle in c['cycles'][13:]:
 assert cycle['literal_trace_version']==28 and cycle['completed_steps']==0
 b=gzip.open(cycle['literal_trace_file'],'rb').read();assert hashlib.sha256(b).hexdigest()==cycle['literal_trace_raw_sha256'];_,prior,_=parse(b);previous.update(prior)
assert not(previous&donors),'Protected basis was changed; fresh symbolic relations required'
scores=[json.loads(l)for l in open('work/8239_full_combined_cost_preview_scores.jsonl')]
scores=sorted((s for s in scores if s['take']and s['source']not in previous),key=lambda s:s['ordinary_G_RAW_bytes']-s['E_RAW_bytes'],reverse=True)
chosen=[s['source']for s in scores[:4]];assert chosen and set(chosen)<=set(ops)
prefix=sys.argv[1];new=struct.pack('<III',0x41533445,28,21)+text(c['active_raw_sha256'])+struct.pack('<I',len(chosen))+b''.join(ops[j]for j in sorted(chosen))+struct.pack('<I',2**32-1)+text('protected_source_donors_only')
file=prefix+'_source_ops.bin.gz';Path(file).write_bytes(gzip.compress(new,mtime=0));sha=hashlib.sha256(new).hexdigest()
result=dict(status='PASS_EXACT_LITERAL_R_SOURCE_SUBSET_OF_INDEPENDENT_PROTECTED_QUOTIENT_RELATIONS',input_raw_sha256=c['active_raw_sha256'],original_input_raw_sha256=parent,original_ops_raw_sha256=original['ops_raw_sha256'],file=file,ops_raw_sha256=sha,selected_destinations=chosen,source_destination_operations=len(chosen),previous_disjoint_destinations=sorted(previous),all_protected_donors_unchanged_in_verified_intervening_E_cycles=True,selection_uses_partial_combined_cost_heuristic_only=True,complete_Gauss_cost_proof_claimed=False,matrix_operation_applied=False)
Path(prefix+'_independent_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('EXACT_LITERAL_PROTECTED_SMALL_SOURCE_BATCH_READY',chosen,sha,flush=True)
