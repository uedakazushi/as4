from pathlib import Path
import subprocess,sys,time
st=time.monotonic()
for j in range(8):
 count=len(list(Path('work/5753_extra_source_samples').glob('*.json.gz')))
 if count>=220:break
 with open('work/5758_extra_source_driver_batch_'+str(j)+'.txt','w')as out:r=subprocess.run([sys.executable,'work/5753_extra_source_exact_samples.py','220'],stdout=out,stderr=subprocess.STDOUT)
 print('EXTRA_SOURCE_DRIVER_BATCH',j,'return',r.returncode,'count',len(list(Path('work/5753_extra_source_samples').glob('*.json.gz'))),'elapsed',time.monotonic()-st,flush=True)
 if r.returncode:break
