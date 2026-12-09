import sympy as sp
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
class FastCombinationLinear(UnitLinear):
 def __init__(self,K,allowed):
  super().__init__(K,allowed);self.combination_log=[];self.derivatives={};self.allowed_polynomials=[K.from_sympy(a).numer for a in allowed]
 def isunit(self,v):
  if not v:return False
  if v in self.cache:return self.cache[v]
  result=True
  for part in [v.numer,v.denom]:
   for factor in self.allowed_polynomials:
    while not part.is_ground:
     quotient,remainder=part.div(factor)
     if remainder:break
     part=quotient
   if not part.is_ground:result=False;break
  self.cache[v]=result;return result
 def combine_rows(self,active):
  K=self.K;pairs=[]
  for col in sorted({j for row in active for j in row}):
   seen=set();entries=[]
   for i,row in enumerate(active):
    v=row.get(col,K.zero)
    if not v or v in seen or -v in seen:continue
    seen.add(v);entries.append((i,v))
   for pos,(i,v) in enumerate(entries):
    for j,w in entries[pos+1:]:pairs.append((len(v.numer)+len(v.denom)+len(w.numer)+len(w.denom),col,i,j,v,w))
  for complexity,col,i,j,v,w in sorted(pairs,key=lambda x:x[:4]):
   candidates=[(K.one,K.one),(K.one,-K.one)]
   for symbol in K.symbols:
    for value in [v,w]:
     key=(value,symbol)
     if key not in self.derivatives:self.derivatives[key]=K.from_sympy(sp.diff(K.to_sympy(value),symbol))
    candidates.append((self.derivatives[w,symbol],-self.derivatives[v,symbol]))
   for aa,bb in candidates:
    value=aa*v+bb*w
    if not self.isunit(value):continue
    for c in [aa,bb]:assert self.isunit(K.from_sympy(sp.denom(sp.cancel(K.to_sympy(c)))))
    row={key:aa*c for key,c in active[i].items()}
    for key,c in active[j].items():row[key]=row.get(key,K.zero)+bb*c
    row={key:c for key,c in row.items() if c}
    self.combination_log.append({'column':col,'entries':[str(K.to_sympy(v)),str(K.to_sympy(w))],'coefficients':[str(K.to_sympy(aa)),str(K.to_sympy(bb))],'unit':str(K.to_sympy(value))})
    print('UNIT COMBINATION',self.combination_log[-1],flush=True)
    return row
  return None
