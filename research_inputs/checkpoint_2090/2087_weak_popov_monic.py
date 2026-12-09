"""Exact univariate module row reduction, with degree-compatible leading terms."""
import time
from flint import fmpq_poly,fmpq
from functools import lru_cache
Z=fmpq_poly([]);ONE=fmpq_poly([1]);FACTORS=[fmpq_poly([j,1]) for j in range(3)]
@lru_cache(None)
def power(j,n):return FACTORS[j]**n
def primitive(row):
 row={j:co for j,co in row.items() if co}
 if not row:return row
 deg,col=leading(row);lc=row[col][deg]
 if lc!=1:row={j:co/lc for j,co in row.items()}
 for k in range(3):
  pp=min(row.values(),key=lambda co:co.degree())
  if pp(-k):continue
  common=pp.gcd(power(k,pp.degree()))
  for co in row.values():
   common=common.gcd(co)
   if common.degree()==0:break
  if common.degree()>0:
   out={}
   for j,co in row.items():
    qq,rem=divmod(co,common);assert not rem
    if qq:out[j]=qq
   row=out
 return row

def leading(row):return max((co.degree(),j) for j,co in row.items())
def minus(row,basis,scalar,shift):
 out=dict(row)
 for j,co in basis.items():
  value=out.get(j,Z)-co.left_shift(shift)*scalar
  if value:out[j]=value
  else:out.pop(j,None)
 return out

def build_basis(rows,bound=90,progress=True):
 start=time.monotonic();basis={};reductions=0;max_initial=max((co.degree() for row in rows for co in row.values()),default=0)
 ordered=sorted(rows,key=lambda row:(len(row),max((co.degree() for co in row.values()),default=-1)))
 for index,original in enumerate(ordered):
  row=primitive(original)
  while row:
   if time.monotonic()-start>bound:raise TimeoutError(('WeakPopovbounded',index,len(basis),reductions))
   deg,col=leading(row)
   if col not in basis:
    scalar=row[col][deg];row={j:co/scalar for j,co in row.items()};basis[col]=row;break
   b=basis[col];bd,_=leading(b)
   if deg<bd:
    scalar=row[col][deg];row={j:co/scalar for j,co in row.items()};basis[col]=row;row=b;b=basis[col];deg=bd;bd,_=leading(b)
   assert leading(b)[1]==col and bd<=deg
   row=minus(row,b,row[col][deg]/b[col][bd],deg-bd);row=primitive(row);reductions+=1
   assert not row or leading(row)<(deg,col),'Leadingtermnotdecreased'
  if progress and (index+1)%50==0:print('WEAK_POPOV_SOURCE',index+1,'basis',len(basis),'reductions',reductions,'seconds',round(time.monotonic()-start,2),'maxdegree',max((leading(rr)[0] for rr in basis.values()),default=-1),flush=True)
 assert all(leading(row)[1]==col for col,row in basis.items())
 assert all(co.degree()<=max_initial for row in basis.values() for co in row.values())
 return basis,{'source_count':len(rows),'rank':len(basis),'reductions':reductions,'seconds':time.monotonic()-start,'max_degree_bound':max_initial}

def remainder(original,basis):
 row=dict(original);out={};steps=0
 while row:
  deg,col=leading(row);b=basis.get(col)
  if b is not None and leading(b)[0]<=deg:
   bd=leading(b)[0];row=minus(row,b,row[col][deg]/b[col][bd],deg-bd)
  else:
   term=fmpq_poly([0]*deg+[row[col][deg]]);out[col]=out.get(col,Z)+term;value=row[col]-term
   if value:row[col]=value
   else:row.pop(col)
  # Scale pending and already accumulated remainder together by a QQ unit.
  if row:
   dd,cc=leading(row);lc=row[cc][dd]
   if lc!=1:row={j:co/lc for j,co in row.items()};out={j:co/lc for j,co in out.items()}
  steps+=1;assert not row or leading(row)<(deg,col)
 return {j:co for j,co in out.items() if co},steps

def controls():
 x=fmpq_poly([0,1]);a=fmpq_poly([1,1]);h=fmpq_poly([-3,1]);sources=[{0:x,1:ONE},{0:ONE,1:x},{0:x*x,1:a}]
 basis,stats=build_basis(sources,progress=False)
 for row in sources:assert not remainder(row,basis)[0]
 combined={j:sources[0].get(j,Z)*a+sources[1].get(j,Z)*h for j in [0,1]};assert not remainder(combined,basis)[0]
 basis,_=build_basis([{0:x},{1:a}],progress=False);assert not remainder({0:ONE,1:ONE},basis)[0]
 basis,_=build_basis([{0:h},{1:ONE}],progress=False);assert remainder({0:ONE},basis)[0]
 assert remainder({0:x*a*fmpq_poly([2,1])},basis)[0]
 print('WEAK_POPOV_EXACT_CONTROLS_PASS',flush=True)
if __name__=='__main__':controls()
