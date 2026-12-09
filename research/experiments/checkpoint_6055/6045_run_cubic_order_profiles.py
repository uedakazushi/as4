from pathlib import Path
import json,time,subprocess,concurrent.futures
st=time.monotonic();inputs=json.load(open('work/6044_cubic_order_profile_inputs.json'))['records'];dest=Path('work/6045_cubic_order_line_profiles');dest.mkdir(exist_ok=True)
def run(rec,var):
 j=rec['profile_index'];prefix=dest/('order'+str(j)+('_k'if var==0 else'_tau'));log=prefix.with_suffix('.txt');report=prefix.with_suffix('.json');begin=time.monotonic()
 with log.open('w')as f:r=subprocess.run(['work/6011_univariate_rational_profile',rec['input_path'],str(report),str(var),str(9 if var==0 else 8),rec['indices_path']],stdout=f,stderr=subprocess.STDOUT,timeout=100)
 print('CUBIC_PROFILE_RETURNED',j,var,r.returncode,'seconds',time.monotonic()-begin,flush=True);return(j,var,r.returncode)
with concurrent.futures.ThreadPoolExecutor(max_workers=4)as pool:
 futures=[pool.submit(run,rec,var)for rec in inputs for var in[0,1]]
 results=[f.result()for f in concurrent.futures.as_completed(futures)]
reports=[]
for rec in inputs:
 j=rec['profile_index'];parts=[json.load(open(dest/('order'+str(j)+suffix+'.json')))for suffix in['_k','_tau']];assert all(p['status']=='FINITE_PRIME_LINE_RATIONAL_INTERPOLANTS_HOLDOUT_PASS_NOT_GENERIC_PROOF'for p in parts);kmax=max(max(r['numerator_degree'],r['denominator_degree'])for r in parts[0]['records']);tmax=max(max(r['numerator_degree'],r['denominator_degree'])for r in parts[1]['records']);row={'profile_index':j,'variable_priority':rec['variable_priority'],'max_sampled_k_degree':kmax,'max_sampled_tau_degree':tmax,'score':(kmax+1)*(tmax+1),'sampled_output_count':len(rec['sampled_output_indices'])};reports.append(row)
reports.sort(key=lambda r:r['score']);report={'status':'FINITE_PRIME_LINE_CUBIC_DEGREE_ORDER_COMPARISON_ONLY_NOT_CHAR0_GB_PROOF','records':reports,'seconds':time.monotonic()-st};Path('work/6045_cubic_order_profile_comparison.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
