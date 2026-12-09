import json,resource,subprocess,sys
index=int(sys.argv[1]);j=json.load(open('work/8355_actual_zero_auxiliary_candidate_scalars.json'))[index];c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert j['input_raw_sha256']==c['active_raw_sha256'];prefix='work/8356_LLL_unit'+str(index)+'_full_preview'
def limit():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
with open(prefix+'_run.txt','w')as out:subprocess.run(['work/8067_native',c['active_matrix_file'],j['file'],prefix,j['input_raw_sha256'],j['raw_sha256'],str(j['source_a']),str(j['pivot_word'])],preexec_fn=limit,stdout=out,stderr=subprocess.STDOUT,check=True,timeout=180)
print('LLL_FULL_SOURCE_UNIT_PREVIEW_COMPLETE',index,json.load(open(prefix+'.json')),flush=True)
