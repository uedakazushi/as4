from pathlib import Path
import os,subprocess,shutil,sys
ROOT=Path.cwd();BUILD=ROOT/'build';env=os.environ.copy();env['TEXMFVAR']=str(BUILD/'texmf-cache');env['TEXMFCACHE']=str(BUILD/'texmf-cache')
for name in ['as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 for j in range(1,4):
  with open('work/4572_'+name+'_pass'+str(j)+'.txt','w')as f:r=subprocess.run(['lualatex','-interaction=nonstopmode','-halt-on-error','-output-directory='+str(BUILD),name+'.tex'],env=env,stdout=f,stderr=subprocess.STDOUT)
  assert r.returncode==0,(name,j,r.returncode)
  log=(BUILD/(name+'.log')).read_text(errors='replace');rerun=any(s in log for s in ['Label(s) may have changed','Rerun to get','There were undefined references','multiply defined'])
  if not rerun:break
 else:raise RuntimeError('UNSTABLE_REFERENCES '+name)
 shutil.copy2(BUILD/(name+'.pdf'),ROOT/(name+'.pdf'));print('BUILT_WITH_EXPLICIT_LEMMA_HYPOTHESIS',name,j,flush=True)
print('PLAN_UNCHANGED_ALREADY_MATCHING_FROM_4560',flush=True)
