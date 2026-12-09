from pathlib import Path
import subprocess,sys,time
st=time.monotonic()
for j in range(6):
 count=len([p for p in Path('work/5798_minusone_samples').glob('*.json.gz')if p.name!='12.json.gz'])
 if count>=180:break
 with open('work/5806_minusone_driver_batch_'+str(j)+'.txt','w')as out:r=subprocess.run([sys.executable,'work/5802_minusone_direct_combined_samples.py','180'],stdout=out,stderr=subprocess.STDOUT)
 print('MINUSONE_DRIVER_BATCH',j,'return',r.returncode,'count',len([p for p in Path('work/5798_minusone_samples').glob('*.json.gz')if p.name!='12.json.gz']),'elapsed',time.monotonic()-st,flush=True)
 if r.returncode:break
