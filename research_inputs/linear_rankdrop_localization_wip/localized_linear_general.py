import sympy as sp
from sympy.polys.matrices import DomainMatrix
from fast_unit_combinations import FastCombinationLinear

class LocalLinear(FastCombinationLinear):
 def coefficients(self,v,w):
  K=self.K
  yield K.one,K.one
  yield K.one,-K.one
  for symbol in K.symbols:
   for value in [v,w]:
    key=(value,symbol)
    if key not in self.derivatives:self.derivatives[key]=K.from_sympy(sp.diff(K.to_sympy(value),symbol))
   yield self.derivatives[w,symbol],-self.derivatives[v,symbol]
 def quotient(self,matrix):
  K=self.K;size=matrix.shape[1];active=[dict(row) for row in matrix.to_dod().values() if row]
  piv=[];rows=[];values=[];T=[{i:K.one} for i in range(size)];B=[{i:K.one} for i in range(size)];operations=[]
  def combine(a,row,b,other):
   ans={j:a*v for j,v in row.items()}
   for j,v in other.items():ans[j]=ans.get(j,K.zero)+b*v
   return {j:v for j,v in ans.items() if v}
  while active:
   choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if v.numer.is_ground and v.denom.is_ground]
   if not choices:choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if self.isunit(v)]
   if not choices:
    ideal_found=False
    for col in sorted({j for row in active for j in row}):
     coredata=[];seen=set()
     for i,row in enumerate(active):
      value=row.get(col,K.zero)
      if not value:continue
      core=value.numer
      for factor in self.allowed_polynomials:
       while not core.is_ground:
        qq,rem=core.div(factor)
        if rem:break
        core=qq
      core=core/core.LC
      if core in seen:continue
      seen.add(core);cc=K.from_sympy(core.as_expr());ratio=cc/value;assert self.isunit(ratio)
      coredata.append((len(core),i,cc,ratio))
     coredata.sort(key=lambda x:x[:2])
     expressions=[K.to_sympy(item[2]) for item in coredata]
     for target in [sp.Integer(1),*self.allowed]:
      quotients,remainder=sp.reduced(target,expressions,*K.symbols)
      if remainder!=0:continue
      newrow={};terms=[]
      for quotient,(_,i,cc,ratio) in zip(quotients,coredata):
       if quotient==0:continue
       coefficient=K.from_sympy(quotient)*ratio
       newrow=combine(K.one,newrow,coefficient,active[i]);terms.append({'row':i,'entry':str(K.to_sympy(active[i][col])),'coefficient':str(K.to_sympy(coefficient))})
      assert self.isunit(newrow[col]);active.append(newrow)
      operations.append({'kind':'row_ideal','column':col,'terms':terms,'unit':str(K.to_sympy(newrow[col]))})
      print('LOCAL IDEAL',col,'terms',len(terms),'unit',str(K.to_sympy(newrow[col])),flush=True)
      ideal_found=True;break
     if ideal_found:break
    if ideal_found:continue
    pairs=[]
    for i,row in enumerate(active):
     entries=list(row.items())
     for pos,(j,v) in enumerate(entries):
      for k,w in entries[pos+1:]:pairs.append((len(v.numer)+len(v.denom)+len(w.numer)+len(w.denom),'column',i,j,k,v,w))
    for col in sorted({j for row in active for j in row}):
     seen=set();entries=[]
     for i,row in enumerate(active):
      v=row.get(col,K.zero)
      if not v or v in seen or -v in seen:continue
      seen.add(v);entries.append((i,v))
     for pos,(i,v) in enumerate(entries):
      for j,w in entries[pos+1:]:pairs.append((len(v.numer)+len(v.denom)+len(w.numer)+len(w.denom),'row',col,i,j,v,w))
    found=False
    for complexity,kind,where,i,j,v,w in sorted(pairs,key=lambda x:x[:5]):
     for a,b in self.coefficients(v,w):
      unit=a*v+b*w
      if not self.isunit(unit):continue
      for cc in [a,b]:assert self.isunit(K.from_sympy(sp.denom(sp.cancel(K.to_sympy(cc)))))
      entry={'kind':kind,'where':where,'indices':[i,j],'entries':[str(K.to_sympy(v)),str(K.to_sympy(w))],'coefficients':[str(K.to_sympy(a)),str(K.to_sympy(b))],'unit':str(K.to_sympy(unit))}
      operations.append(entry);print('LOCAL OP',kind,where,i,j,'unit',entry['unit'],flush=True)
      if kind=='row':active.append(combine(a,active[i],b,active[j]))
      else:
       assert i not in piv and j not in piv
       for row in active+rows+T:
        x=row.get(i,K.zero);y=row.get(j,K.zero);newi=a*x+b*y;newj=-w*x+v*y
        if newi:row[i]=newi
        else:row.pop(i,None)
        if newj:row[j]=newj
        else:row.pop(j,None)
       bi,bj=B[i],B[j];B[i]=combine(v/unit,bi,w/unit,bj);B[j]=combine(-b/unit,bi,a/unit,bj)
      found=True;break
     if found:break
    if not found:raise AssertionError(('no localized unit operation',matrix.shape,len(active),[{j:str(K.to_sympy(v)) for j,v in row.items()} for row in active[:2]]))
    continue
   _,i,col=min(choices);row=active.pop(i);value=row[col];values.append(str(K.to_sympy(value)));row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row)
   new=[]
   for other in active:
    c=other.get(col,K.zero)
    if c:other=combine(K.one,other,-c,row)
    if other:new.append(other)
   active=new
  free=[i for i in range(size) if i not in piv];coord={j:{i:K.one} for i,j in enumerate(free)}
  for col,row in reversed(list(zip(piv,rows))):
   out={}
   for j,v in row.items():
    if j==col:continue
    for k,c in coord[j].items():out[k]=out.get(k,K.zero)-v*c
   coord[col]={j:v for j,v in out.items() if v}
  C0=DomainMatrix({j:row for j,row in coord.items() if row},(size,len(free)),K)
  TD=DomainMatrix({j:row for j,row in enumerate(T) if row},(size,size),K);BD=DomainMatrix({j:row for j,row in enumerate(B) if row},(size,size),K)
  assert TD*BD==DomainMatrix.eye(size,K)
  C=TD*C0;basis=BD.extract(free,list(range(size)))
  assert (matrix*C).is_zero_matrix and basis*C==DomainMatrix.eye(len(free),K)
  return C,basis,{'shape':matrix.shape,'rank':len(piv),'pivots':piv,'values':values,'free_after_column_changes':free,'localized_operations':operations}
