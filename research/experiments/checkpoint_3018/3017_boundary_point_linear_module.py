from pathlib import Path
prefix=Path('work/3014_eta1_three_boundary_points.py').read_text().split("raw=cubes+")[0]
exec(compile(prefix,'original17_native','exec'))
from flint import nmod_mat
import itertools
prime=1009;mons=[]
for ix in itertools.combinations_with_replacement(range(12),4):
 m=[0]*12
 for k in ix:m[k]+=1
 mons.append(tuple(m))
where={m:i for i,m in enumerate(mons)};reports=[]
for xq in [fmpq(-2),fmpq(2),fmpq(-5,2)]:
 xx=int(xq.numerator)*pow(int(xq.denominator),-1,prime)%prime;inv={}
 def ev(p):
  d={}
  for m,c in p.to_dict().items():
   den=int(c.denominator)
   if den not in inv:inv[den]=pow(den,-1,prime)
   mm=m[:12];d[mm]=(d.get(mm,0)+int(c.numerator)*inv[den]*pow(xx,int(m[-2]),prime))%prime
  return {m:c for m,c in d.items()if c}
 rows=[]
 for ix,p in nn['sources']:
  r=ev(p);rows.append([r.get(m,0)for m in mons])
 for p in cubes:
  r=ev(p)
  for j in range(12):
   row=[0]*len(mons)
   for m,c in r.items():mm=list(m);mm[j]+=1;row[where[tuple(mm)]]=c
   rows.append(row)
 E,rank=nmod_mat(rows,prime).rref();j=0;piv=[]
 for i in range(rank):
  while not E[i,j]:j+=1
  piv.append(j);j+=1
 B=nmod_mat([[int(E[i,j])for j in range(E.ncols())]for i in range(rank)],prime);P=ev(nn['SS']);target=[]
 for k in range(12):
  row=[0]*len(mons)
  for m,c in P.items():mm=list(m);mm[k]+=1;row[where[tuple(mm)]]=c
  target.append(row)
 T=nmod_mat(target,prime);res=T-nmod_mat([[int(T[i,j])for j in piv]for i in range(12)],prime)*B;rec={'point':[str(xq),'1'],'prime':prime,'quartic_rank':rank,'P_times_linear_residual_rank':res.rank(),'linear_necessity_dimension':12-res.rank(),'P_times_S_member':not any(res[11,j]for j in range(res.ncols())),'individual_P_times_Z_members':[not any(res[i,j]for j in range(res.ncols()))for i in range(12)],'seconds':time.monotonic()-start};reports.append(rec);print(rec,flush=True)
Path('work/3017_boundary_point_linear_module.json').write_text(json.dumps({'status':'POINT_GF_DIAGNOSTIC_ONLY','results':reports},indent=2)+'\n')
