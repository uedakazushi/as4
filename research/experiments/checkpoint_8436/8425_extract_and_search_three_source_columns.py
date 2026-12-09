"""Three fixed actual source columns, transposed to a bounded unit search.
Coordinate indices are NOT actual source keys; results are functional candidates.
"""
from pathlib import Path
import json,gzip,hashlib,subprocess,resource,importlib,time
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(11,772)and c['active_raw_sha256']=='f14f64248ebb9e7db172afc59f9e4f6153fbd2ffa133f568e49c5b47b1e9d70b'
reader=importlib.import_module('7953_compile_discovery_traces_to_full_R_circuit');x=c['cycles'][-1];raw=gzip.open(x['literal_trace_file'],'rb').read();assert hashlib.sha256(raw).hexdigest()==x['literal_trace_raw_sha256'];r=reader.Reader(raw);assert(r.u32(),r.u32())==(0x41533454,27);ns,nt=r.u32(),r.u32();assert r.text()==x['input_raw_sha256'];keys=[r.u32()for _ in range(ns+nt)];assert r.u32()==3 and r.u32()==1464 and r.u64()==0
for _ in range(r.u32()):r.u32();r.item()
key,pivot=r.col();words=sorted(set(pivot)-{0});assert key==1464 and len(words)==x['output_rows']==130
chosen=[178,216,1419];selection='work/8425_three_source_full_row_selection.txt';Path(selection).write_text(''.join(str(key)+' '+str(w)+'\n'for key in chosen for w in words));assert len(chosen)*len(words)<=512
prefix='work/8425_three_actual_source_columns';start=time.monotonic()
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
with open(prefix+'_extraction_run.txt','w')as log:subprocess.run(['work/8208_native',c['active_matrix_file'],prefix,c['active_raw_sha256'],selection],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=330,preexec_fn=limits)
data=json.load(open(prefix+'.json'));assert data['input_raw_sha256']==c['active_raw_sha256']and data['sources']==153
manifests=[]
def pack(path):
 p=Path(path);b=p.read_bytes();z=Path(str(p)+'.gz');assert not z.exists()
 with gzip.GzipFile(str(z),'wb',mtime=0,compresslevel=3)as out:out.write(b)
 assert gzip.decompress(z.read_bytes())==b
 manifests.append(dict(original=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),backup=str(z),backup_sha256=hashlib.sha256(z.read_bytes()).hexdigest(),restore_python=f'import gzip,shutil; shutil.copyfileobj(gzip.open({str(z)!r},"rb"),open({str(p)!r},"wb"))'));p.unlink();return str(z)
full_backup=pack(prefix+'.json');summaries=[];candidates=[]
for source in chosen:
 records=[a for a in data['records']if a['source']==source];mapping={i:a['word']for i,a in enumerate(records)};pseudo=dict(input_raw_sha256=data['input_raw_sha256'],original_source=source,coordinate_mapping=mapping,records=[dict(a,source=i,word=source)for i,a in enumerate(records)],actual_source_mass=next(a for a in data['source_mass']if a['source']==source),source_role_not_coordinate_role=True)
 inp='work/8425_transposed_source'+str(source)+'.json';out='work/8425_source'+str(source)+'_unit_search.json';Path(inp).write_text(json.dumps(pseudo,indent=2)+'\n')
 with open('work/8425_source'+str(source)+'_unit_search_run.txt','w')as log:subprocess.run(['.venv/bin/python','work/8184_find_all_S21_anchor_unit_combinations.py',inp,out,'2'],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=100,preexec_fn=limits)
 search=json.load(open(out));summary=dict(source=source,available_actual_coordinate_numerators=len(records),candidates=len(search['candidates']),time_guard_reached=search['time_guard_reached'],seconds=search['seconds']);summaries.append(summary)
 for C in search['candidates']:
  item=dict(C,actual_source=source,actual_coordinate_mapping=mapping,within_existing_functional_support16=len(C['coefficients'])<=16,actual_source_global_NN=pseudo['actual_source_mass']['NN'],independent_ZZ_and_R_functional_binding_pending=True)
  candidates.append(item)
 pack(inp);pack(out);print('ACTUAL_SOURCE_COLUMN_DUAL_UNIT_SEARCH',json.dumps(summary),flush=True)
Path('work/8425_exact_extraction_and_search_backups.json').write_text(json.dumps(dict(status='PASS_ALL_RAW_BYTES_EXACT_GZIP_BACKUPS_AND_RESTORE_COMMANDS',files=manifests),indent=2)+'\n')
Path('work/8425_dual_source_column_unit_candidates.json').write_text(json.dumps(dict(status='CANDIDATE_ACTUAL_COLUMN_NUMERATOR_IDENTITIES_TO_KNOWN_UNITS_REQUIRE_INDEPENDENT_INTEGER_AND_FUNCTIONAL_SCALAR_CHECKS',input_raw_sha256=data['input_raw_sha256'],full_native_extraction_backup=full_backup,original_sources=chosen,summaries=summaries,candidates=candidates,coordinate_indices_are_not_actual_source_keys=True,unknown_polynomial_inverse_used=False,actual_module_operation_applied=False,seconds=time.monotonic()-start),indent=2)+'\n');print('DUAL_COLUMN_UNIT_SEARCH_RESULT',len(candidates),'seconds',time.monotonic()-start,flush=True)
