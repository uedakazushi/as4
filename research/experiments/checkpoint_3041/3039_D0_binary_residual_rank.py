from pathlib import Path
import gzip,pickle,json,time
from flint import nmod_mat
start=time.monotonic();ip=Path('work/3038_D0_target_residuals.binary.gz');prime=1000000007;records=[]
with gzip.open(ip,'rb')as st:
 h=pickle.load(st)
 for i in range(h['target_count']):records.append(pickle.load(st))
 assert pickle.load(st)['roundtrips_exact']
results=[]
for xx in [4,6,1,3]:
 rows=[];allmons=set()
 for packed,x,e,loc in records:
  den,dimension,width,exps,nums=packed;assert dimension==14 and width==1 and e==0 and loc[2]==0;assert den%prime;d={}
  for k,c in enumerate(nums):
   m=exps[k*14:(k+1)*14];assert m[-1]==0;mon=tuple(m[:12]);d[mon]=(d.get(mon,0)+c*pow(xx,m[-2],prime))%prime
  rows.append(d);allmons.update(d)
 mons=sorted(allmons);A=nmod_mat([[r.get(m,0)for m in mons]for r in rows],prime);E,rank=A.rref();j=0;cols=[]
 for i in range(rank):
  while not E[i,j]:j+=1
  cols.append(j);j+=1
 ET,r2=A.transpose().rref();assert r2==rank;j=0;inds=[]
 for i in range(rank):
  while not ET[i,j]:j+=1
  inds.append(j);j+=1
 result={'xi':xx,'prime':prime,'residual_rows':len(rows),'residual_rank':rank,'independent_rows':inds,'pivot_compact_monomials':[list(mons[j])for j in cols]};results.append(result);print(result,flush=True)
Path('work/3039_D0_binary_residual_rank.json').write_text(json.dumps({'status':'POINT_GF_RESIDUAL_DIAGNOSTIC_ONLY','source_binary':str(ip),'basis_count':h['basis_count'],'results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
