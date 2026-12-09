"""Exact quotient reconstruction using only declared localization units."""
def unit_quotient(data,ncols,K,allowed,trace):
 def goodpoly(pp):
  if not pp:return False
  while pp.total_degree()>0:
   gg=pp.gcd(allowed)
   if gg.total_degree()==0:return False
   pp=pp//gg
  return True
 def unit(co):return goodpoly(co.den) and goodpoly(co.real*co.real+co.imag*co.imag)
 active=[dict(row) for row in data.values() if row];piv=[];rows=[]
 while active:
  choice=None
  for i in sorted(range(len(active)),key=lambda i:len(active[i])):
   for j,co in active[i].items():
    if unit(co):choice=i,j,co;break
   if choice:break
  if choice is None:raise AssertionError(('NEEDS_OPEN_COVER',len(active),min(len(row) for row in active)))
  ind,col,value=choice;row=active.pop(ind);trace.append(value);row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row);new=[]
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
 free=[i for i in range(ncols) if i not in piv];coord={j:{i:K.one} for i,j in enumerate(free)}
 for col,row in reversed(list(zip(piv,rows))):
  out={}
  for j,v in row.items():
   if j==col:continue
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)-v*c
  coord[col]={j:v for j,v in out.items() if v}
 for i,j in enumerate(free):assert coord[j]=={i:K.one}
 for row in data.values():
  out={}
  for j,v in row.items():
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)+v*c
  assert all(not v for v in out.values())
 return coord,free,piv
