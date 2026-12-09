from pathlib import Path
import json,subprocess,resource,time
start=time.monotonic();c=json.load(open('work/8121_sparse_source_candidate_chain.json'))
assert c['candidate_pool_completed_unit_pivots']==10 and c['candidate_pool_source_AXPY_operations']==501
p=c['active_matrix_file'];sha=c['active_raw_sha256']
def bound():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
for exe,args,log in [('work/8198_native',[p,'work/8375_G10_expanded_numerators',sha],'work/8375_expanded_extract_run.txt'),('work/8076_native',[p,'work/8375_G10_source_proportional_diagnostic.json',sha],'work/8375_proportional_run.txt')]:
 with open(log,'w')as out:subprocess.run([exe]+args,check=True,stdout=out,stderr=subprocess.STDOUT,timeout=330,preexec_fn=bound)
d=json.load(open('work/8375_G10_expanded_numerators.json'));assert d['input_raw_sha256']==sha and d['sources']==154
rows={}
for r in d['records']:rows.setdefault(r['word'],[]).append(r)
report=dict(status='PASS_NEW_INPUT_DIAGNOSTIC_ONLY_NO_MODULE_OPERATION',input_raw_sha256=sha,sources=d['sources'],actual_cells=d['actual_cells'],all_NN=d['all_NN'],known_unit_source_cells=d['known_unit_source_cells'],selected_cells=d['selected_cells'],zero_sources=[r['source']for r in d['source_mass']if not r['NN']],rows=[dict(word=w,small_records=len(rs),carriers=[dict(source=r['source'],terms=len(r['N']),degree=max(a+b for a,b,n in r['N']),tau_degree=max(b for a,b,n in r['N']))for r in sorted(rs,key=lambda r:(len(r['N']),r['source']))[:4]])for w,rs in sorted(rows.items(),key=lambda x:(min(len(r['N'])for r in x[1]),-len(x[1])))],seconds=time.monotonic()-start)
Path('work/8375_G10_diagnostic_summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items()if k!='rows'}),flush=True)
print('BEST_ROW_CARRIERS',json.dumps(report['rows'][:12]),flush=True)
