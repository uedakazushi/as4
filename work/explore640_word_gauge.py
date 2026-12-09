exec(open('work/explore639_word_frame_pfaffians.py').read().split('@lru_cache')[0])
rows=[];rhs=[];pos=[]
for j in range(18):
 es=[]
 for a,b in combinations(range(12),2):
  pp=W[a][b]
  if pp and next(iter(pp))[j]:
   mon,co=next(iter(pp.items()));es.append((a,b,int(bool(co.y))))
 assert len(es)==2;aa,bb=es;row=0
 for v in aa[:2]+bb[:2]:row^=1<<v
 rows.append(row);rhs.append(aa[2]^bb[2]);pos.append(es)
def solve(ys):
 rr=[[a,b]for a,b in zip(rows,ys)];piv=[];r=0
 for k in range(12):
  hit=next((j for j in range(r,len(rr))if(rr[j][0]>>k)&1),None)
  if hit is None:continue
  rr[r],rr[hit]=rr[hit],rr[r]
  for j in range(len(rr)):
   if j!=r and(rr[j][0]>>k)&1:rr[j][0]^=rr[r][0];rr[j][1]^=rr[r][1]
  piv.append(k);r+=1
 if any(a==0 and b for a,b in rr):return None
 x=0
 for j,k in enumerate(piv):x|=rr[j][1]<<k
 return x
sol=solve(rhs);print('GF2_GAUGE',sol,flush=True)
if sol is None:
 for parity in range(1<<12):
  sums=[sum((parity>>v)&1 for v in es[0][:2])-sum((parity>>v)&1 for v in es[1][:2])for es in pos]
  if any(v%2 for v in sums):continue
  y=[(2*b-a)//2%2 for a,b in zip(sums,rhs)];corr=solve(y)
  if corr is not None:
   print('Z4_GAUGE',[(parity>>j&1)+2*(corr>>j&1)for j in range(12)],flush=True);break
 else:print('NO_Z4_GAUGE',flush=True)
