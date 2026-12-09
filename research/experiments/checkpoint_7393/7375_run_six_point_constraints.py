import subprocess
from concurrent.futures import ThreadPoolExecutor

def run(args,prefix):
 with open(prefix+'.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=900)
run(['.venv/bin/python','work/7373_bind_five_exact_points_independently.py'],'work/7373_bind_five_exact_points_independently')
with ThreadPoolExecutor(max_workers=2)as pool:
 jobs=[pool.submit(run,['.venv/bin/python','work/7374_restrict_cached_kernel_at_new_points.py','work/7344_degree2_raw.json','work/7375_degree2_raw_cached_restriction'],'work/7375_degree2_raw_cached_restriction'),pool.submit(run,['.venv/bin/python','work/7371_multi_point_global_covector_search.py','2','unscaled_rows','work/7375_degree2_raw_full_six_points','1000000007'],'work/7375_degree2_raw_full_six_points')]
 for j in jobs:j.result()
print('DONE_SIX_POINT_BOTH_METHODS',flush=True)
