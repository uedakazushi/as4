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
for xq,eq in [(fmpq(4),fmpq(4)),(fmpq(6),fmpq(9)),(fmpq(1),fmpq(1,4)),(fmpq(-1),fmpq(1,4)),(fmpq(3),fmpq(9,4))]:
 xx=int(xq.numerator)*pow(int(xq.denominator),-1,prime)%prime;ee=int(eq.numerator)*pow(int(eq.denominator),-1,prime)%prime;inv={}
 def ev(p):
  d={}
  for m,c in p.to_dict().items():
   den=int(c.denominator)
   if den not in inv:inv[den]=pow(den,-1,prime)
   mm=m[:12];d[mm]=(d.get(mm,0)+int(c.numerator)*inv[den]*pow(xx,int(m[-2]),prime)*pow(ee,int(m[-1]),prime))%prime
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
 T=nmod_mat(target,prime);res=T-nmod_mat([[int(T[i,j])for j in piv]for i in range(12)],prime)*B;forms=[{3:1,5:-1},{1:1,10:-1,9:3-xx,11:2*(ee+xx)},{4:1,10:-1,9:2,11:xx+ee},{7:1,10:-1,9:-2,11:-3*xx}];members=[not any(sum(int(res[i,j])*c for i,c in form.items())%prime for j in range(res.ncols()))for form in forms];rec={'canonical_point':[str(xq),str(eq)],'known_model_P_linear_membership':members,'prime':prime,'quartic_rank':rank,'P_times_linear_residual_rank':res.rank(),'linear_necessity_dimension':12-res.rank(),'P_times_S_member':not any(res[11,j]for j in range(res.ncols())),'individual_P_times_Z_members':[not any(res[i,j]for j in range(res.ncols()))for i in range(12)],'seconds':time.monotonic()-start};reports.append(rec);print(rec,flush=True)
Path('work/3032_D0_point_rank_and_planes.json').write_text(json.dumps({'status':'POINT_GF_DIAGNOSTIC_ONLY','results':reports},indent=2)+'\n')
