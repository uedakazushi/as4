"""Exact Gaussian rational-function Hilbert computation with degree-aware pivots.

For two polynomial parameters. Pivot choice affects performance only; all
original rows annihilate the computed quotient map and free rows are an
identity at every degree, as in exact_multivariate_hilbert.
"""
import time
def cost(c):
 deg=[p.degrees()for p in[c.real,c.imag,c.den]if p];return(max(d[1]for d in deg),sum(max(0,d[1])for d in deg),max(d[0]for d in deg),sum(len(p)for p in[c.real,c.imag,c.den]))
def quotient(data,ncols,K):
 active=[dict(row)for row in data.values()if row];piv=[];rows=[]
 while active:
  smallest=min(map(len,active));candidates=[j for j,row in enumerate(active)if len(row)==smallest];choices=[]
  for j in candidates[:12]:
   col=min(active[j],key=lambda c:cost(active[j][c]));choices.append((cost(active[j][col]),j,col))
  _,ind,col=min(choices);row=active.pop(ind);value=row[col];row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row);new=[]
  for other in active:
   c=other.get(col,K.zero)
   if c:
    other=dict(other)
    for j,v in row.items():
     value=other.get(j,K.zero)-c*v
     if value:other[j]=value
     else:other.pop(j,None)
   if other:new.append(other)
  active=new
 free=[i for i in range(ncols)if i not in piv];coord={j:{i:K.one}for i,j in enumerate(free)}
 for col,row in reversed(list(zip(piv,rows))):
  out={}
  for j,v in row.items():
   if j==col:continue
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)-v*c
  coord[col]={j:v for j,v in out.items()if v}
 for i,j in enumerate(free):assert coord[j]=={i:K.one}
 for row in data.values():
  out={}
  for j,v in row.items():
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)+v*c
  assert all(not v for v in out.values())
 return coord,free,piv

def hilbert(relations,K,last_degree):
 mult={i:{i:K.one} for i in range(4)};dimensions=[1,4];report=[];start=time.monotonic()
 for n in range(2,last_degree+1):
  data={}
  for prefix in range(dimensions[n-2]):
   for ell,relation in enumerate(relations):
    row={}
    for i,j,coefficient in relation:
     for k,value in mult[4*prefix+i].items():
      key=4*k+j;row[key]=row.get(key,K.zero)+coefficient*value
    row={k:value for k,value in row.items() if value}
    if row:data[len(relations)*prefix+ell]=row
  shape=(len(relations)*dimensions[n-2],4*dimensions[n-1]);mult,free,pivots=quotient(data,shape[1],K)
  dimensions.append(len(free));report.append({'degree':n,'shape':shape,'rank':len(pivots),'dimension':len(free),'free_columns':free})
  print('NATIVE DEGREE',n,'dimension',len(free),'elapsed',time.monotonic()-start,flush=True)
 return dimensions,report
