from pathlib import Path
import json,subprocess,resource,time
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));d=json.load(open('work/8408_candidate_pool_cycle023_compound_compressed_fresh_small_numerators.json'));assert c['active_raw_sha256']==d['input_raw_sha256'];groups=sorted({r['source']for r in d['records']});summaries=[];candidates=[]
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
for source in groups:
 records=[r for r in d['records']if r['source']==source];mapping={i:r['word']for i,r in enumerate(records)};p='work/8426_source'+str(source)+'_transposed.json';o='work/8426_source'+str(source)+'_unit_search.json';Path(p).write_text(json.dumps(dict(input_raw_sha256=d['input_raw_sha256'],original_source=source,coordinate_mapping=mapping,records=[dict(r,source=i,word=source)for i,r in enumerate(records)]),indent=2)+'\n')
 with open('work/8426_source'+str(source)+'_search_run.txt','w')as log:subprocess.run(['.venv/bin/python','work/8184_find_all_S21_anchor_unit_combinations.py',p,o,'2'],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=100,preexec_fn=limits)
 search=json.load(open(o));summaries.append(dict(source=source,rows=len(records),candidates=len(search['candidates']),seconds=search['seconds'],time_guard_reached=search['time_guard_reached']))
 for C in search['candidates']:candidates.append(dict(C,actual_source=source,actual_coordinate_mapping=mapping,within_existing_functional_support16=len(C['coefficients'])<=16,independent_integer_and_R_functional_binding_pending=True))
Path('work/8426_small_column_unit_candidates.json').write_text(json.dumps(dict(status='CANDIDATE_DUAL_UNIT_IDENTITIES_FROM_FRESH_SMALL_COLUMN_COMPONENTS',input_raw_sha256=d['input_raw_sha256'],summaries=summaries,candidates=candidates,actual_module_operation_applied=False),indent=2)+'\n');print(json.dumps(summaries),flush=True)
