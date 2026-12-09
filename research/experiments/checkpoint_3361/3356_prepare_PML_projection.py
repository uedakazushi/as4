from pathlib import Path
import json,time,subprocess,os
st=time.monotonic();d=json.loads(Path('work/3352_PML_even_M5_targets.json').read_text());rep=json.loads(Path('research/experiments/checkpoint_3338/3330_representative_curves.json').read_text());keep={tuple(m):i for i,m in enumerate(rep['compact_rows'])};cols={i:keep[tuple(m)]for i,m in enumerate(d['compact_monomials'])if tuple(m)in keep};body=[]
with open('work/3352_PML_even_M5_targets.coo')as f:
 header=f.readline().split();prime,m,n,_=map(int,header)
 for line in f:
  a,b,rest=line.split(' ',2);j=cols.get(int(b))
  if j is not None:body.append(a+' '+str(j)+' '+rest)
p=Path('work/3356_PML_projected_M5.coo')
with p.open('w')as f:f.write(f'{prime} {m} {len(cols)} {len(body)}\n');f.writelines(body)
Path('work/3356_PML_projected_M5.json').write_text(json.dumps({'status':'PROJECTION_FOR_DISCOVERY_FULL_SOURCE_VERIFICATION_REQUIRED','rows':m,'projected_components':len(cols),'full_components':n,'entries':len(body),'target_start':2955,'compact_rows':rep['compact_rows'],'seconds':time.monotonic()-st},indent=2,default=int)+'\n');print('PROJECTED_PML_READY',m,len(cols),len(body),time.monotonic()-st,flush=True)
