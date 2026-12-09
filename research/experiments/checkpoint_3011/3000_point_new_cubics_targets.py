from pathlib import Path
base=Path('work/2984_point_fixed_degree_S_closure.py').read_text().split('rows=[]\nfor p in sources:')[0]
exec(compile(base,'source_and_modular_tools','exec'))
import gzip,pickle
cubics=[ev(p.p)for p in cubic_rows]
with gzip.open('work/2994_iterated_cubic.binary.gz','rb')as stream:
 hdr=pickle.load(stream)
 for i in range(hdr['new_cubic_count']):
  packed,x,e,loc=pickle.load(stream);den,dim,width,exponents,nums=packed;assert dim==14 and width==1;dd={};di=pow(den,-1,prime)
  for k,c in enumerate(nums):
   mon=exponents[k*14:(k+1)*14];m=tuple(mon[:12]);dd[m]=(dd.get(m,0)+c*di*pow(xx,mon[-2],prime)*pow(ee,mon[-1],prime))%prime
  cubics.append({m:c for m,c in dd.items()if c})
cubmons0=mons(11,3);quadmons=mons(12,2);cubmons=cubmons0+[m[:11]+(m[11]+1,)for m in quadmons];cw={m:i for i,m in enumerate(cubmons)};CA=nmod_mat([[r.get(m,0)for m in cubmons]for r in cubics],prime);CE,crank=CA.rref();j=0;cp=[]
for i in range(crank):
 while not CE[i,j]:j+=1
 cp.append(j);j+=1
czrank=sum(j<len(cubmons0)for j in cp);print('POINT_NEW_CUBICS_RANKS',len(cubics),crank,czrank,'QUADRATIC_KERNEL',crank-czrank,flush=True)
rows=[]
for ix,p in nn['sources']:
 r=ev(p);rows.append([r.get(m,0)for m in allmons])
for r in cubics:
 for k in range(12):
  row=[0]*len(allmons)
  for m,c in r.items():mm=list(m);mm[k]+=1;row[where[tuple(mm)]]=c
  rows.append(row)
# Reuse exact model target construction, then only one modular row reduction.
rest=Path('work/2984_point_fixed_degree_S_closure.py').read_text();targetcode=rest[rest.index("model=json.loads"):rest.index('T=nmod_mat(targetrows,prime);records=')];exec(compile(targetcode,'targets','exec'))
T=nmod_mat(targetrows,prime);E,rank=nmod_mat(rows,prime).rref();j=0;piv=[]
for i in range(rank):
 while not E[i,j]:j+=1
 piv.append(j);j+=1
B=nmod_mat([[int(E[i,j])for j in range(E.ncols())]for i in range(rank)],prime);res=T-nmod_mat([[int(T[i,j])for j in piv]for i in range(9)],prime)*B
out={'status':'POINT_GF_DIAGNOSTIC_ONLY','point':[xx,ee],'prime':prime,'cubic_sources':len(cubics),'cubic_rank':crank,'cubic_zero_S_rank':czrank,'quadratic_kernel_rank':crank-czrank,'quartic_rank':rank,'P_linear_target_residual_rank':res.rank(),'individual_target_membership':[not any(res[i,j]for j in range(res.ncols()))for i in range(9)],'seconds':time.monotonic()-start};Path('work/3000_point_new_cubics_targets.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
