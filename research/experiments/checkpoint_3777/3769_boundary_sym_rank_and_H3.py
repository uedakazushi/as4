from pathlib import Path
s=Path('work/3765_last_two_rank.py').read_text();s=s[:s.index('exec(compile(s')]
exec(compile(s,'prepare_ranks','exec'))
# s now contains the actual closed model loop and full rank calculation.
needle="print('ACTUAL_FULL_C_RANK',zval,sexpr,rank,flush=True)"
extra="""
  def rowrank(rows,ncols):
   M=[r[:]for r in rows];rank=0;piv=[]
   for col in range(ncols):
    choice=next((i for i in range(rank,len(M))if M[i][col].norm()),None)
    if choice is None:assert all(not M[i][col]for i in range(rank,len(M)));continue
    M[rank],M[choice]=M[choice],M[rank];iv=F.one/M[rank][col];M[rank]=[c*iv for c in M[rank]]
    for i in range(rank+1,len(M)):
     c=M[i][col]
     if c:M[i]=[u-c*v for u,v in zip(M[i],M[rank])]
    piv.append(col);rank+=1
    if rank==len(M):break
   return rank,piv
  symrank,_=rowrank(C[:6],12);_,cols=rowrank(C,12);cols=cols[:6];Z=F.zero;O=F.one;half=O/2;LL=[[Z]*12 for _ in range(16)];im=lift(ii)
  for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,lift(xx))]]):
   for row,c in terms:LL[row][col]=c
  for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
  RR=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in cols]for i in range(16)]
  sources=[]
  for k in range(6):
   for gen in range(4):
    r=[Z]*64;t=[Z]*64
    for ij in range(16):r[4*ij+gen]=RR[ij][k];t[16*gen+ij]=RR[ij][k]
    sources.extend([r,t])
  rank3,_=rowrank(sources,64);print('BOUNDARY_SYM_RANK_H3',sexpr,symrank,64-rank3,flush=True)
"""
assert needle in s;s=s.replace(needle,needle+extra);exec(compile(s,'rank_and_H3','exec'))
