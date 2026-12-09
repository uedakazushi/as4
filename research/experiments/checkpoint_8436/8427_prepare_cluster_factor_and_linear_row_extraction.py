from pathlib import Path
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
import json,resource,concurrent.futures
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert c['active_raw_sha256']=='f14f64248ebb9e7db172afc59f9e4f6153fbd2ffa133f568e49c5b47b1e9d70b';ns=c['cycles'][-1]['output_source_count'];trace=json.load(open('work/8403_candidate_pool_cycle022_functional_row_extension_source_mass_and_units.json'));sources=[r['source']for r in trace['source_mass']if r['source']!=1464];assert len(sources)==ns==153
factors={4144:15*t-2,4311744544:15*t-2,4296015904:405*t*t-1154*t+104,68720525344:459*t*t-1454*t+72};raw=struct.pack('<IIIIII',0x41533456,21,0,1,0,len(factors))
for w,F in sorted(factors.items()):raw+=item(w,F)
path='work/8427_G11_cluster_candidate_row_factors.bin.gz';sha=save(path,raw);selection='work/8427_actual_row4144_all_sources.txt';Path(selection).write_text(''.join(str(key)+' 4144\n'for key in sources))
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
def run(args,log):
 with open(log,'w')as out:subprocess.run(args,stdout=out,stderr=subprocess.STDOUT,check=True,timeout=330,preexec_fn=limits)
# Independent diagnostics; neither writes a candidate matrix or the ledger.
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:
 jobs=[pool.submit(run,['work/8193_native',c['active_matrix_file'],path,'work/8427_G11_cluster_full_row_factor_preview',c['active_raw_sha256'],sha],'work/8427_cluster_factor_preview_run.txt'),pool.submit(run,['work/8208_native',c['active_matrix_file'],'work/8427_actual_G11_row4144_numerators',c['active_raw_sha256'],selection],'work/8427_row4144_extraction_run.txt')]
 for job in jobs:job.result()
print('CLUSTER_FACTORS_AND_ALL_ACTUAL_ROW4144_DIAGNOSTICS_COMPLETE',flush=True)
