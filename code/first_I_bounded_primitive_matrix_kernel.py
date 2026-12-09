"""Exact primitive sparse kernel with an actual indexed rank minor.

The caller supplies its bounded field. No degree/term/bit/product cap is
changed.120s stage;all original kernel entries are remultiplied exactly.
"""
import signal,time
from first_I_primitive_tower_rows import primitive


def primitive_kernel(rows,K,label='primitive_matrix'):
 start=time.monotonic();signal.alarm(120);m,n=len(rows),len(rows[0]);assert m*n<=2000000;zero=K.zero
 A=[primitive({j:c for j,c in enumerate(row)if c},K)[0]if any(row)else{}for row in rows];labels=list(range(m));pivs=[];chosen=[]
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(min(m,n)):
  choices=[(score(c),i,j)for i in range(k,m)for j,c in A[i].items()if j not in pivs and c]
  if not choices:break
  _,i,col=min(choices);A[k],A[i]=A[i],A[k];labels[k],labels[i]=labels[i],labels[k];pivs.append(col);chosen.append(labels[k]);a=A[k][col]
  for i in range(k+1,m):
   b=A[i].get(col,zero)
   if b:
    raw={j:a*A[i].get(j,zero)-b*A[k].get(j,zero)for j in A[i].keys()|A[k].keys()};raw={j:c for j,c in raw.items()if c};A[i]=primitive(raw,K)[0]if raw else{}
  print('EXACT_PRIMITIVE_KERNEL',label,k,'seconds',time.monotonic()-start,'degree',K.max_degrees,'products',K.multiplications,flush=True)
 rank=len(pivs);free=[j for j in range(n)if j not in pivs];B=[[K(int(i==j))for j in free]for i in range(n)]
 for k in range(rank-1,-1,-1):
  col=pivs[k]
  for h in range(len(free)):B[col][h]=-sum((c*B[j][h]for j,c in A[k].items()if j!=col),zero)/A[k][col]
 assert all(not sum((rows[i][j]*B[j][h]for j in range(n)),zero)for i in range(m)for h in range(len(free)));assert all(B[j][h]==int(i==h)for i,j in enumerate(free)for h in range(len(free)));signal.alarm(0);assert time.monotonic()-start<120
 return{'basis':B,'rank':rank,'free_columns':free,'actual_rank_minor_rows':chosen,'actual_rank_minor_columns':pivs,'all_original_kernel_entries_exact_zero':True,'all_free_projection_entries_exact_identity':True,'seconds':time.monotonic()-start}
