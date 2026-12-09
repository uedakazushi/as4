from pathlib import Path
prefix=Path('work/2981_binary_functional_unit_quartic.py').read_text().split('assert len(sources)==700;digest=')[0]
exec(compile(prefix,'source700','exec'))
import itertools
from flint import nmod_mat

def mons(n,d):
 answer=[]
 for ix in itertools.combinations_with_replacement(range(n),d):
  m=[0]*12
  for j in ix:m[j]+=1
  answer.append(tuple(m))
 return answer
zero_mons=mons(11,4);cubmons=mons(12,3);allmons=zero_mons+[m[:11]+(m[11]+1,)for m in cubmons];where={m:i for i,m in enumerate(allmons)};results=[];prime=1009
for xx,ee in [(7,11),(3,5)]:
 A=nmod_mat(len(sources),len(allmons),prime);inverses={}
 for i,p in enumerate(sources):
  for m,c in p.p.to_dict().items():
   den=int(c.denominator)
   if den not in inverses:inverses[den]=pow(den,-1,prime)
   col=where[m[:12]];co=int(c.numerator)*inverses[den]*pow(xx,int(m[-2])+p.x,prime)*pow(ee,int(m[-1])+p.e,prime)%prime;A[i,col]=(int(A[i,col])+co)%prime
 E,rank=A.rref();j=0;piv=[]
 for i in range(rank):
  while not E[i,j]:j+=1
  piv.append(j);j+=1
 zero_rank=sum(j<len(zero_mons)for j in piv);new_cubic_rank=rank-zero_rank
 result={'point':[xx,ee],'prime':prime,'full_quartic_rank':rank,'zero_S_quartic_rank':zero_rank,'S_divided_cubic_rank':new_cubic_rank,'previous_cubic_rank':16,'additional_cubic_dimension':new_cubic_rank-16};results.append(result);print(result,time.monotonic()-start,flush=True)
Path('work/2982_point_iterated_cubic_saturation.json').write_text(json.dumps({'status':'POINT_GF_DIAGNOSTIC_ONLY','results':results},indent=2)+'\n')
