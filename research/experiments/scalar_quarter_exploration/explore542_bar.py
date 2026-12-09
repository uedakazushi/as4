exec(open('work/explore533_apolar.py').read().split("if __name__")[0])
from itertools import product

def comp(total,n):
 if not n:
  if not total:yield()
  return
 for d in range(1,min(4,total)+1):
  for tail in comp(total-d,n-1):yield(d,)+tail
for internal in [4,5,6]:
 chains={h:[tuple(zip(ds,idxs))for ds in comp(internal,h)for idxs in product(*[range(dims[d])for d in ds])]for h in range(1,min(internal,5)+1)};ranks={1:0}
 for h in range(2,min(internal,5)+1):
  target={w:j for j,w in enumerate(chains[h-1])};rows=[[0]*len(chains[h])for _ in target]
  for col,bar in enumerate(chains[h]):
   for slot in range(h-1):
    (da,ia),(db,ib)=bar[slot:slot+2];d=da+db
    if d>4:continue
    w=4**db*words[da][ia]+words[db][ib]
    for k in range(dims[d]):
     co=int(coordinates[d][w,k])
     if co:
      new=bar[:slot]+((d,k),)+bar[slot+2:];r=target[new];rows[r][col]=(rows[r][col]+(-1)**slot*co)%p
  M=mat(rows,len(chains[h]));_,piv=rref(M);ranks[h]=len(piv);print('BAR',internal,h,M.nrows(),M.ncols(),'RANK',len(piv),flush=True)
  if internal==6 and h==4:break
 print('HOMOLOGY',{h:len(chains[h])-ranks.get(h,0)-ranks[h+1]for h in range(1,max(ranks))},flush=True)
