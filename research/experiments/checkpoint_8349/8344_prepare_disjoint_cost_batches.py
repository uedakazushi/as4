from pathlib import Path
import json,gzip,hashlib,struct,importlib
reader=importlib.import_module('7953_compile_discovery_traces_to_full_R_circuit');cert=json.load(open('work/8340_quadratic_row_division_independent_certificate.json'));raw=gzip.open(cert['file'],'rb').read();assert hashlib.sha256(raw).hexdigest()==cert['ops_raw_sha256'];r=reader.Reader(raw);assert(r.u32(),r.u32(),r.u32())==(0x41533445,28,21);sha=r.text();assert sha==cert['input_raw_sha256'];chunks={}
for _ in range(r.u32()):
 a=r.p;key=r.u32()
 for _ in range(r.u32()):r.u32();r.item()
 chunks[key]=raw[a:r.p]
assert r.u32()==2**32-1 and r.text()=='protected_source_donors_only'and r.p==len(raw)
fresh=json.load(open('work/8330_current_quadratic_row_numerators.json'));mass={r['source']:r['NN']for r in fresh['source_mass']};keys=sorted(chunks,key=lambda key:(-mass[key],key));assert len(keys)==136;groups=[keys[i:i+34]for i in range(0,len(keys),34)];results=[]
for i,keys in enumerate(groups):
 b=struct.pack('<III',0x41533445,28,21)+reader.text(sha)+struct.pack('<I',len(keys))+b''.join(chunks[key]for key in sorted(keys))+struct.pack('<I',2**32-1)+reader.text('protected_source_donors_only');name='work/8344_cost_batch'+str(i)+'_ops.bin.gz';Path(name).write_bytes(gzip.compress(b,mtime=0));results.append(dict(index=i,file=name,raw_sha256=hashlib.sha256(b).hexdigest(),destinations=keys,source_destination_operations=len(keys)))
Path('work/8344_disjoint_cost_batches.json').write_text(json.dumps(dict(status='PASS_EXACT_LITERAL_SUBSETS_DISJOINT_DESTINATIONS_PROTECTED_CARRIER_AND_UNIT_DONORS',input_raw_sha256=sha,original_ops_file=cert['file'],original_ops_raw_sha256=cert['ops_raw_sha256'],batches=results),indent=2)+'\n');print('DISJOINT_COST_BATCHES_READY',list(map(len,groups)))
