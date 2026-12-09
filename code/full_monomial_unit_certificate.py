"""Exact unit-operation certificate that raw columns span every monomial row."""
from pathlib import Path
import time
from flint import fmpq_poly
zero=fmpq_poly([]);one=fmpq_poly([1])
def exact_divide(a,b):
 q,r=divmod(a,b);assert not r;return q

def verify_full_monomial_units(source_columns,monomial_rows,transcript_path,allowed_factors):
 st=time.monotonic();allowed={tuple(r['coefficients'])for r in allowed_factors};seen=set();calls=0
 def bad(poly):
  nonlocal calls
  if not poly or poly.degree()==0:return
  poly=poly/poly.leading_coefficient();key=tuple(map(str,poly.coeffs()))
  if key in seen:return
  seen.add(key);co,fs=poly.factor();reconstructed=fmpq_poly([co])
  for f,e in fs:
   reconstructed=reconstructed*f**e;assert tuple(map(str,(f/f.leading_coefficient()).coeffs()))in allowed,('UNRECORDED_PARAMETER_DIVISION',str(f))
  assert reconstructed==poly;calls+=1
 def primitive(col):
  if not col:return
  h=next(iter(col.values()))
  for p in col.values():
   h=h.gcd(p)
   if h.degree()==0:break
  h=h/h.leading_coefficient();bad(h)
  for r in list(col):col[r]=exact_divide(col[r],h)
  scalar=col[min(col)].leading_coefficient()
  for r in list(col):col[r]=col[r]/scalar
 cols=[dict(c)for c in source_columns];incidence={r:set()for r in monomial_rows}
 for key,col in enumerate(cols):
  primitive(col)
  for r in col:assert r in incidence;incidence[r].add(key)
 lines=Path(transcript_path).read_text().splitlines();header=list(map(int,lines[0].split()));steps=[tuple(map(int,line.split()))for line in lines[1:]];assert header[1]==len(steps)==len(monomial_rows);assert len(set(k for k,r in steps))==len(steps);assert {r for k,r in steps}==set(monomial_rows)
 for index,(key,rk)in enumerate(steps):
  pivot=cols[key];assert rk in pivot and pivot[rk];p=pivot[rk];bad(p)
  for other in list(incidence[rk]):
   if other==key:continue
   col=cols[other];a=col[rk];h=p.gcd(a);p1=exact_divide(p,h);a1=exact_divide(a,h)
   if p1!=one:
    for r in list(col):col[r]=col[r]*p1
   for r,value in pivot.items():
    new=col.get(r,zero)-a1*value
    if new:col[r]=new;incidence[r].add(other)
    elif r in col:del col[r];incidence[r].discard(other)
   assert rk not in col;primitive(col)
  for r in pivot:incidence[r].remove(key)
  cols[key]={}
  if(index+1)%50==0:print('ACTUAL_FULL_MONOMIAL_UNIT_PIVOTS',index+1,len(steps),time.monotonic()-st,flush=True)
 assert not any(cols);return {'status':'PASS_RAW_ORIGINAL_FULL_MONOMIAL_ROW_MODULE_BY_RECORDED_UNITS','source_columns':len(source_columns),'monomial_rows':len(monomial_rows),'pivots':len(steps),'checked_distinct_parameter_division_classes':calls,'seconds':time.monotonic()-st}
