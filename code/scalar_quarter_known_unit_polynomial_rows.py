"""Primitive polynomial rows, cancelling only u,u+1,u+2 and QQ units."""
from flint import fmpq_poly
FACTORS=[fmpq_poly([j,1]) for j in range(3)]
def primitive_with_unit_ratio(original):
 row={j:co for j,co in original.items() if co};assert row
 for j in range(3):
  pp=min(row.values(),key=lambda co:co.degree())
  if pp(-j):continue
  common=pp.gcd(FACTORS[j]**pp.degree())
  for co in row.values():
   common=common.gcd(co)
   if common.degree()==0:break
  if common.degree()>0:
   new={}
   for col,co in row.items():
    qq,rem=divmod(co,common);assert not rem
    if qq:new[col]=qq
   row=new
 col=next(iter(row));ratio,rem=divmod(original[col],row[col]);assert not rem
 assert all(original[j]==ratio*row[j] for j in original)
 pp=ratio;exponents=[]
 for j in range(3):
  degree=0
  if pp.degree()>0 and pp(-j)==0:
   common=pp.gcd(FACTORS[j]**pp.degree());degree=common.degree();pp=pp//common
  exponents.append(degree)
 assert pp.degree()==0 and pp[0]
 return row,{'constant':str(pp[0]),'unit_exponents':exponents,'ratio':str(ratio)}
