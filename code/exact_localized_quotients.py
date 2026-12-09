"""Exact localized quotient bases with unimodular row and column operations.

A quotient returns a kernel coordinate map C and polynomial representatives L,
with matrix*C=0 and L*C=I. Every inverted pivot and every multiplier denominator
is checked against the explicitly supplied localization factors.
Native FLINT fractions are an arithmetic backend, not parameter sampling.
"""
import sympy as s
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from sympy.polys.matrices import DomainMatrix
class CoordinateLinear(BezoutLinear):
 """Unit row elimination with unimodular column combinations; kernel bases, not monomial quotient bases."""
 def quotient(self,matrix):
  K=self.K;active=[dict(r) for r in matrix.to_dod().values() if r];piv=[];rows=[];values=[];T=DomainMatrix.eye(matrix.shape[1],K).to_dod();ops=[]
  while active:
   choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if v.numer.is_ground and v.denom.is_ground]
   if not choices:choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if self.isunit(v)]
   if not choices:
    immediate=None
    for row in sorted(active,key=len):
     for ca,va in row.items():
      for cb,vb in row.items():
       if ca==cb:continue
       for scalar in [1,-1,2,-2,4,-4,8,-8,16,-16,32,-32,64,-64]:
        unit=vb+scalar*va
        if unit and self.isunit(unit):immediate=(ca,cb,K(scalar),unit);break
       if immediate:break
      if immediate:break
     if immediate:break
    if immediate:
     ca,cb,scalar,unit=immediate;assert ca not in piv and cb not in piv
     for row in active+rows+list(T.values()):
      value=row.get(cb,K.zero)+scalar*row.get(ca,K.zero)
      if value:row[cb]=value
      else:row.pop(cb,None)
     ops.append({'method':'early elementary column operation','target_column':cb,'source_column':ca,'coefficient':str(K.to_sympy(scalar)),'new_unit':str(K.to_sympy(unit))})
     continue
    combined=self.combine_rows(active)
    if combined:active.append(combined);continue
    combined=None
    for col in sorted({j for row in active for j in row}):
     entries=[(i,row[col]) for i,row in enumerate(active) if row.get(col,K.zero)]
     for at,(i,value) in enumerate(entries):
      for j,other in entries[at+1:]:
       n1,d1=s.cancel(K.to_sympy(value)).as_numer_denom();n2,d2=s.cancel(K.to_sympy(other)).as_numer_denom()
       for variable in sorted(n1.free_symbols|n2.free_symbols,key=str):
        try:ca,cb,gcd=s.gcdex(n1,n2,variable)
        except (ValueError,NotImplementedError):continue
        ca=s.cancel(ca*d1);cb=s.cancel(cb*d2)
        if not self.isunit(K.from_sympy(gcd)):continue
        if not all(self.isunit(K.from_sympy(s.denom(vv))) for vv in [ca,cb]):continue
        ca=K.from_sympy(ca);cb=K.from_sympy(cb);row={key:ca*val for key,val in active[i].items()}
        for key,val in active[j].items():row[key]=row.get(key,K.zero)+cb*val
        row={key:val for key,val in row.items() if val};assert row[col]==K.from_sympy(gcd)
        combined=row;self.combination_log.append({'method':'Bezout over parameter field, all multiplier denominators checked as localization units','variable':str(variable),'entries':[str(K.to_sympy(value)),str(K.to_sympy(other))],'coefficients':[str(K.to_sympy(ca)),str(K.to_sympy(cb))],'unit':str(gcd)})
        break
       if combined:break
      if combined:break
     if combined:break
    if combined:active.append(combined);continue
    found=None
    for row in sorted(active,key=len):
     for a,va in row.items():
      for b,vb in row.items():
       if a==b:continue
       for c in [1,-1,2,-2,4,-4,8,-8,16,-16,32,-32,64,-64]:
        value=vb+c*va
        if value and self.isunit(value):found=(a,b,K(c),value);break
       if found:break
      if found:break
     if found:break
    if not found:
     block=None
     for row in sorted(active,key=len):
      entries=list(row.items())
      for at,(a,va) in enumerate(entries):
       for b,vb in entries[at+1:]:
        n1,d1=s.cancel(K.to_sympy(va)).as_numer_denom();n2,d2=s.cancel(K.to_sympy(vb)).as_numer_denom()
        for variable in sorted(n1.free_symbols|n2.free_symbols,key=str):
         try:ca,cb,gcd=s.gcdex(n1,n2,variable)
         except (ValueError,NotImplementedError):continue
         ca=s.cancel(ca*d1);cb=s.cancel(cb*d2);gg=K.from_sympy(gcd)
         if not self.isunit(gg):continue
         if not all(self.isunit(K.from_sympy(s.denom(vv))) for vv in [ca,cb]):continue
         ca=K.from_sympy(ca);cb=K.from_sympy(cb);assert ca*va+cb*vb==gg
         block=(a,b,ca,cb,-vb/gg,va/gg);break
        if block:break
       if block:break
      if block:break
     if not block:raise AssertionError(('no unimodular unit combination',matrix.shape,[[str(K.to_sympy(v)) for v in row.values()] for row in active[:2]]))
     a,b,ca,cb,da,db=block;assert a not in piv and b not in piv and ca*db-cb*da==K.one
     for row in active+rows+list(T.values()):
      olda=row.get(a,K.zero);oldb=row.get(b,K.zero)
      for col,val in [(a,ca*olda+cb*oldb),(b,da*olda+db*oldb)]:
       if val:row[col]=val
       else:row.pop(col,None)
     ops.append({'columns':[a,b],'block':[[str(K.to_sympy(ca)),str(K.to_sympy(da))],[str(K.to_sympy(cb)),str(K.to_sympy(db))]],'determinant':1,'unit':str(gcd)})
     continue
    a,b,c,value=found;assert a not in piv and b not in piv
    for row in active+rows:
     val=row.get(b,K.zero)+c*row.get(a,K.zero)
     if val:row[b]=val
     else:row.pop(b,None)
    for row in T.values():
     val=row.get(b,K.zero)+c*row.get(a,K.zero)
     if val:row[b]=val
     else:row.pop(b,None)
    ops.append({'target_column':b,'source_column':a,'coefficient':str(K.to_sympy(c)),'new_unit':str(K.to_sympy(value))})
    continue
   _,i,col=min(choices);row=active.pop(i);value=row[col];values.append(str(K.to_sympy(value)));row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row)
   new=[]
   for other in active:
    c=other.get(col,K.zero)
    if c:
     other=dict(other)
     for j,v in row.items():
      val=other.get(j,K.zero)-c*v
      if val:other[j]=val
      else:other.pop(j,None)
    if other:new.append(other)
   active=new
  free=[i for i in range(matrix.shape[1]) if i not in piv];coord={j:{i:K.one} for i,j in enumerate(free)}
  for col,row in reversed(list(zip(piv,rows))):
   out={}
   for j,v in row.items():
    if j==col:continue
    for kk,c in coord[j].items():out[kk]=out.get(kk,K.zero)-v*c
   coord[col]={j:v for j,v in out.items() if v}
  C=DomainMatrix({j:row for j,row in coord.items() if row},(matrix.shape[1],len(free)),K)
  transform=DomainMatrix(T,(matrix.shape[1],matrix.shape[1]),K);C=transform*C
  self.representatives=transform.inv().extract(free,list(range(matrix.shape[1])))
  assert (self.representatives*C-DomainMatrix.eye(len(free),K)).is_zero_matrix
  assert all(self.isunit(K.from_sympy(s.denom(s.cancel(K.to_sympy(v))))) for row in self.representatives.to_dod().values() for v in row.values())
  assert (matrix*C).is_zero_matrix
  return C,free,{'shape':matrix.shape,'rank':len(piv),'pivots':piv,'values':values,'free_in_transformed_coordinates':free,'unimodular_column_operations':ops,'kernel_basis_not_monomial_quotient':True}

import sympy as s
from sympy.polys.domains.field import Field
from exact_multivariate_hilbert import FractionField,Fraction
from sympy.polys.matrices import DomainMatrix
class PolyView:
 def __init__(self,p):self.p=p
 @property
 def is_ground(self):return self.p.total_degree()<=0
Fraction.numer=property(lambda a:PolyView(a.n))
Fraction.denom=property(lambda a:PolyView(a.d))
Fraction.__hash__=lambda a:hash((str(a.n),str(a.d)))
Fraction.__pos__=lambda a:a
def power(a,n):
 assert isinstance(n,int)
 if n<0:return Fraction(a.K,a.d**(-n),a.n**(-n))
 return Fraction(a.K,a.n**n,a.d**n,False)
Fraction.__pow__=power
Fraction.__rtruediv__=lambda a,b:a.K(b)/a
class FastDomain(FractionField,Field):
 is_Field=True;is_Exact=True;is_FiniteField=False;is_QQ=False;is_ZZ=False;is_EX=False;is_EXRAW=False
 dtype=Fraction;has_assoc_Ring=False
 @property
 def symbols(self):return self.variables
 def __str__(self):return 'NativeQQ('+','.join(map(str,self.variables))+')'
 def __eq__(self,other):return self is other
 def __hash__(self):return id(self)
 def characteristic(self):return 0
 def to_sympy(self,value):
  def convert(poly):return s.Add(*[s.Rational(int(co.numerator),int(co.denominator))*s.prod(v**int(n) for v,n in zip(self.variables,m)) for m,co in poly.to_dict().items()])
  return convert(value.n)/convert(value.d)
 def convert(self,value,base=None):
  if isinstance(value,Fraction):assert value.K is self;return value
  if base is not None:return self.from_sympy(base.to_sympy(value))
  return self.from_sympy(s.sympify(value))
 def convert_from(self,value,base):return self.from_sympy(base.to_sympy(value))
 def get_field(self):return self
 def exquo(self,a,b):return a/b
 def quo(self,a,b):return a/b
 def div(self,a,b):return a/b,self.zero
 def is_zero(self,a):return not a
 def is_one(self,a):return a==self.one
 def canonical_unit(self,a):return self.one
class FastLinear(CoordinateLinear):
 def __init__(self,K,allowed):
  super().__init__(K,allowed);self.native_allowed=[]
  for a in allowed:
   n=K.from_sympy(a).n;self.native_allowed.append(n/n.leading_coefficient())
 def combine_rows(self,active):
  K=self.K;derivatives={}
  def derivative(value,index):
   key=(value,index)
   if key not in derivatives:derivatives[key]=Fraction(K,value.n.derivative(index)*value.d-value.n*value.d.derivative(index),value.d*value.d)
   return derivatives[key]
  for col in sorted({j for row in active for j in row}):
   entries=[(i,row[col]) for i,row in enumerate(active) if row.get(col,K.zero)]
   for at,(i,value) in enumerate(entries):
    for j,other in entries[at+1:]:
     for index in range(len(K.variables)):
      av=derivative(value,index);aw=derivative(other,index);unit=aw*value-av*other
      if not self.isunit(unit):continue
      assert self.isunit(Fraction(K,av.d,K.onepoly)) and self.isunit(Fraction(K,aw.d,K.onepoly))
      row={key:aw*c for key,c in active[i].items()}
      for key,c in active[j].items():row[key]=row.get(key,K.zero)-av*c
      row={key:c for key,c in row.items() if c}
      self.combination_log.append({'column':col,'method':'native exact derivative combination','entries':[str(value),str(other)],'coefficients':[str(aw),str(-av)],'unit':str(unit)})
      return row
  return None
 def isunit(self,value):
  if not value:return False
  if value.n.total_degree()<=0 and value.d.total_degree()<=0:return True
  if value in self.cache:return self.cache[value]
  factors=value.n.factor()[1]+value.d.factor()[1]
  result=all(any(f/f.leading_coefficient()==a for a in self.native_allowed) for f,power in factors)
  self.cache[value]=result;return result

def quotient_with_unit_minor(matrix,rows,cols,linear):
 """Certify a whole quotient using one invertible minor and a full kernel check."""
 K=linear.K;cols=list(cols);rows=list(rows);square=matrix.extract(rows,cols);det=square.det();assert linear.isunit(det)
 if len(cols)==matrix.shape[1]:
  C=DomainMatrix({},(matrix.shape[1],0),K)
  assert (matrix*C).is_zero_matrix
  return C,[],{'shape':matrix.shape,'rank':len(cols),'unit_minor_rows':rows,'unit_minor_columns':cols,'unit_minor_determinant':str(s.factor(K.to_sympy(det))),'free':[],'original_kernel_and_free_identity_checked':True}
 echelon=(square.inv()*matrix.extract(rows,list(range(matrix.shape[1])))).to_dod()
 free=[j for j in range(matrix.shape[1]) if j not in cols];data={j:{i:K.one} for i,j in enumerate(free)}
 for i,j in enumerate(cols):data[j]={k:-echelon[i].get(f,K.zero) for k,f in enumerate(free) if echelon[i].get(f,K.zero)}
 C=DomainMatrix(data,(matrix.shape[1],len(free)),K)
 assert (matrix*C).is_zero_matrix
 assert (C.extract(free,list(range(len(free))))-DomainMatrix.eye(len(free),K)).is_zero_matrix
 assert all(linear.isunit(Fraction(K,value.d,K.onepoly)) for row in C.to_dod().values() for value in row.values())
 return C,free,{'shape':matrix.shape,'rank':len(cols),'unit_minor_rows':rows,'unit_minor_columns':cols,'unit_minor_determinant':str(s.factor(K.to_sympy(det))),'free':free,'original_kernel_and_free_identity_checked':True}

def quotient_with_any_unit_minor(matrix,rank,linear):
 from itertools import combinations
 for rows in combinations(range(matrix.shape[0]),rank):
  for cols in combinations(range(matrix.shape[1]),rank):
   determinant=matrix.extract(rows,cols).det()
   if not linear.isunit(determinant):continue
   return quotient_with_unit_minor(matrix,rows,cols,linear)
 raise AssertionError(('no unit minor of required rank',matrix.shape,rank))
