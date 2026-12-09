from pathlib import Path
prefix=Path('work/2982_point_iterated_cubic_saturation.py').read_text().split('results=[];prime=1009')[0]
exec(compile(prefix,'source700','exec'))
prime=1009;xx,ee=7,11;inverses={}
def ev(p):
 out={}
 for m,c in p.to_dict().items():
  den=int(c.denominator)
  if den not in inverses:inverses[den]=pow(den,-1,prime)
  key=m[:12];out[key]=(out.get(key,0)+int(c.numerator)*inverses[den]*pow(xx,int(m[-2]),prime)*pow(ee,int(m[-1]),prime))%prime
 return {m:c for m,c in out.items()if c}
rows=[]
for p in sources:
 row=[0]*len(allmons)
 for m,c in ev(p.p).items():row[where[m]]=c
 # Laurent shifts are nonzero scalar and do not change the span.
 rows.append(row)
model=json.loads(Path('work/2887_reduced_B_model.json').read_text());P=ev(nn['SS']);t,rho=s.symbols('t rho',real=True);targetrows=[]
for j in [1,2,3,4,5,6,7,8,10]:
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));a=s.diff(expr,t).subs({xi:xx,eta:ee});b=expr.subs({t:0,xi:xx,eta:ee});a=int(a.p)*pow(int(a.q),-1,prime)%prime;b=int(b.p)*pow(int(b.q),-1,prime)%prime;row=[0]*len(allmons)
 for m,c in P.items():
  for k,v in [(j,1),(9,-a),(11,-b)]:
   mm=list(m);mm[k]+=1;col=where[tuple(mm)];row[col]=(row[col]+c*v)%prime
 targetrows.append(row)
T=nmod_mat(targetrows,prime);records=[];previous=0
for iteration in range(8):
 E,rank=nmod_mat(rows,prime).rref();j=0;piv=[]
 for i in range(rank):
  while not E[i,j]:j+=1
  piv.append(j);j+=1
 zrank=sum(j<len(zero_mons)for j in piv);cubicrank=rank-zrank;B=nmod_mat([[int(E[i,j])for j in range(E.ncols())]for i in range(rank)],prime);res=T-nmod_mat([[int(T[i,j])for j in piv]for i in range(9)],prime)*B
 rec={'iteration':iteration,'quartic_rank':rank,'zero_S_rank':zrank,'cubic_kernel_rank':cubicrank,'P_linear_target_residual_rank':res.rank(),'individual_target_membership':[not any(res[i,j]for j in range(res.ncols()))for i in range(9)],'seconds':time.monotonic()-start};records.append(rec);print(rec,flush=True)
 if rank==previous or time.monotonic()-start>90:break
 previous=rank;rows=[[int(E[i,j])for j in range(E.ncols())]for i in range(rank)]
 for i in range(zrank,rank):
  cubic={cubmons[j]:int(E[i,len(zero_mons)+j])for j in range(len(cubmons))if E[i,len(zero_mons)+j]}
  for k in range(11):
   row=[0]*len(allmons)
   for m,c in cubic.items():mm=list(m);mm[k]+=1;row[where[tuple(mm)]]=c
   rows.append(row)
Path('work/2984_point_fixed_degree_S_closure.json').write_text(json.dumps({'status':'POINT_GF_DIAGNOSTIC_ONLY','point':[xx,ee],'prime':prime,'records':records},indent=2)+'\n')
