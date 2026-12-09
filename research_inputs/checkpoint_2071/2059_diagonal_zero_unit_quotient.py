import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
TRACE_PIVOTS=[]
def quotient(data,ncols,K):
 u,A,B=K.parameters;tau=u+1;allowed=K(u*tau*(tau+1)*B*(tau**3+tau*(A+B)-A*B)*(A*B+A+B+tau*tau)*(A+tau*tau)).real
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
  ind,col,value=choice;row=active.pop(ind);TRACE_PIVOTS.append(value);row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row);new=[]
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
if __name__=='__main__':
 ns={'quotient':quotient,'TRACE_PIVOTS':TRACE_PIVOTS};source=Path('work/2054_diagonal_zero_native_main.py').read_text().replace('from exact_multivariate_hilbert import quotient','')
 try:
  exec(source,ns);K=ns['K'];m2=ns['m2'];from itertools import product
  rels=[[(j,k,m2[4*j+k].get(col,K.zero)) for j,k in product(range(4),repeat=2) if m2[4*j+k].get(col,K.zero)] for col in range(10)];mult={i:{i:K.one} for i in range(4)};dims=[1,4]
  for n in range(2,6):
   data={}
   for pre in range(dims[n-2]):
    for ell,rel in enumerate(rels):
     row={}
     for i,j,co in rel:
      for k,c in mult[4*pre+i].items():row[4*k+j]=row.get(4*k+j,K.zero)+co*c
     row={j:co for j,co in row.items() if co}
     if row:data[10*pre+ell]=row
   mult,free,piv=quotient(data,4*dims[n-1],K);dims.append(len(free));print('MAIN_UNIT_DUAL_DEGREE',n,len(free),flush=True)
  assert dims==[1,4,6,4,1,0];factors=set()
  for co in TRACE_PIVOTS:
   for pp in [co.real*co.real+co.imag*co.imag,co.den]:
    for fac,multiplicity in pp.factor()[1]:factors.add(str(fac))
  report={'status':'ALL_DECLARED_OPEN_FIBERS_PASS','dual_Hilbert':dims,'all_pivot_norm_factors':sorted(factors),'pivot_count':len(TRACE_PIVOTS)};print('MAIN_UNIT_ALL_PASS',factors,flush=True)
 except Exception as error:report={'status':'UNRESOLVED','error':type(error).__name__+':'+str(error)};print('MAIN_UNIT_UNRESOLVED',report,flush=True)
 Path('work/2059_diagonal_zero_unit_quotient.json').write_text(json.dumps(report,indent=2)+'\n')
