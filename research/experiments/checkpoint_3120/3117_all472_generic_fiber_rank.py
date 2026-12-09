from pathlib import Path
prefix=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text().split('polys=[];descriptors=[];seen=set()')[0]
exec(compile(prefix,'all472_exact_sources','exec'))
from flint import nmod_mat
prime=1000000007;point=(3,5)
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];targets=[nn['SS']*f for f in forms]
def specialized(p):
 d={}
 for m,c in p.to_dict().items():
  cp=m[:12];d[cp]=(d.get(cp,0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(point[0],int(m[-2]),prime)*pow(point[1],int(m[-1]),prime))%prime
 return {m:c for m,c in d.items()if c}
ds=[specialized(p)for p in sources+targets];mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),len(ds),prime)
for j,dd in enumerate(ds):
 for m,c in dd.items():A[where[m],j]=c
R,rank=A.rref();j=0;pivots=[]
for i in range(rank):
 while not R[i,j]:j+=1
 pivots.append(j);j+=1
membership=[len(sources)+i not in pivots for i in range(5)];out={'status':'GF_FIBER_DIAGNOSTIC_NOT_GLOBAL_OR_QQ_PROOF','point':point,'prime':prime,'sources':len(sources),'shape':[len(mons),len(ds)],'rank_with_targets':rank,'source_rank':sum(j<len(sources)for j in pivots),'five_P_linear_membership':membership,'seconds':time.monotonic()-start};Path('work/3117_all472_generic_fiber_rank.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
