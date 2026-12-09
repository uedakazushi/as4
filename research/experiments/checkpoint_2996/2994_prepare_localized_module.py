from pathlib import Path
p=Path('work/2981_binary_functional_unit_quartic.py').read_text().split("with gzip.open('work/2960_cubic_cache")[0]+Path('work/2992_resumed_primitive_zero_module.py').read_text().split("exec(compile(prefix,'laurent_tools','exec'))\n",1)[1];a=p.index('class Laurent:');b=p.index('zerolp=Laurent(',a)
cls='''localization_factors=(g[-2]**2-4*g[-1],g[-1]-g[-2]+1,9*g[-1]-2*g[-2]**2-g[-2]+1)
class Laurent:
 __slots__=('p','x','e','loc','cache','unit_data')
 def __init__(self,p,x=0,e=0,loc=(0,0,0)):
  self.cache=None;self.unit_data=None;loc=list(loc)
  if not p:self.p=p;self.x=self.e=0;self.loc=(0,0,0);return
  mon=p.term_content().monoms()[0];a,b=int(mon[-2]),int(mon[-1]);p=p if not(a or b)else p//(g[-2]**a*g[-1]**b)
  for k,F in enumerate(localization_factors):
   if loc[k]>0:p=p*F**loc[k];loc[k]=0
   while loc[k]<0:
    q,r=divmod(p,F)
    if r:break
    p=q;loc[k]+=1
  self.p=p;self.x=int(x+a);self.e=int(e+b);self.loc=tuple(loc)
 def __bool__(self):return bool(self.p)
 def __neg__(self):return Laurent(-self.p,self.x,self.e,self.loc)
 def __add__(self,o):
  if not self:return o
  if not o:return self
  x=min(self.x,o.x);e=min(self.e,o.e);loc=tuple(min(a,b)for a,b in zip(self.loc,o.loc));p=self.p*g[-2]**(self.x-x)*g[-1]**(self.e-e);q=o.p*g[-2]**(o.x-x)*g[-1]**(o.e-e)
  for k,F in enumerate(localization_factors):p=p*F**(self.loc[k]-loc[k]);q=q*F**(o.loc[k]-loc[k])
  return Laurent(p+q,x,e,loc)
 def __sub__(self,o):return self+-o
 def __mul__(self,o):return Laurent(self.p*o.p,self.x+o.x,self.e+o.e,tuple(a+b for a,b in zip(self.loc,o.loc)))
 def groups(self):
  if self.cache is None:
   d={}
   for m,c in self.p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
   self.cache={m:Laurent(ctx.from_dict(v),self.x,self.e,self.loc)for m,v in d.items()}
  return self.cache
 def coefficient(self,m):
  if self.cache is not None:return self.cache.get(m,zerolp)
  low=0;high=len(self.p)
  while low<high:
   middle=(low+high)//2
   if self.p.monomial(middle)[:12]>m:low=middle+1
   else:high=middle
  dd={}
  while low<len(self.p):
   mon=self.p.monomial(low)
   if mon[:12]!=m:break
   dd[(0,)*12+mon[-2:]]=self.p.coefficient(low);low+=1
  return Laurent(ctx.from_dict(dd),self.x,self.e,self.loc)if dd else zerolp
 def unit(self):
  if self.unit_data is not None:return self.unit_data is not False
  if not self.p or any(any(m[:12])for m in self.p.monoms()):self.unit_data=False;return False
  q=self.p;powers=[0,0,0]
  for k,F in enumerate(localization_factors):
   while q.total_degree()>0:
    qq,r=divmod(q,F)
    if r:break
    q=qq;powers[k]+=1
  if q.total_degree()!=0:self.unit_data=False;return False
  self.unit_data=(q.leading_coefficient(),powers);return True
 def inverse_unit(self):
  assert self.unit();co,powers=self.unit_data
  return Laurent(ctx.constant(1/co),-self.x,-self.e,tuple(-a-b for a,b in zip(self.loc,powers)))
 def encode(self):return {'polynomial':str(self.p),'xi_shift':self.x,'eta_shift':self.e,'localized_parameter_shifts':list(self.loc)}
'''
p=p[:a]+cls+p[b:]
p=p.replace("v['xi_shift'],v['eta_shift'])","v['xi_shift'],v['eta_shift'],tuple(v.get('localized_parameter_shifts',(0,0,0))))")
p=p.replace('z*xi*eta-1','z*xi*eta*(xi^2-4*eta)*(eta-xi+1)*(9*eta-2*xi^2-xi+1)-1')
p=p.replace("int(m[0]-m[2]),int(m[1]-m[2]))","int(m[0]-m[2]),int(m[1]-m[2]),(-int(m[2]),)*3)")
p=p.replace("ctx.constant(1/lc),-c.x,-c.e)","ctx.constant(1/lc),-c.x,-c.e,tuple(-v for v in c.loc))")
p=p.replace("ctx.constant(X[h,k]/lc),-a-c.x,-b-c.e)","ctx.constant(X[h,k]/lc),-a-c.x,-b-c.e,tuple(-v for v in c.loc))")
p=p.replace("if common.total_degree()==0:break\n if common is None", "if common.total_degree()==0:break\n if common is not None:\n  for F in localization_factors:\n   while common.total_degree()>0:\n    qq,rr=divmod(common,F)\n    if rr:break\n    common=qq\n if common is None")
p=p.replace("if r['last']==len(basis) and primitive(r['row'])","if r['last']==len(basis)")
p=p.replace("Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e)","Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e,row.loc)")
p=p.replace("Laurent(full.p//g[11],full.x,full.e)","Laurent(full.p//g[11],full.x,full.e,full.loc)")
# The old binary reader has no localization shifts, and is used only once.
p=p.replace("gzip.open('work/2985_iterated_cubic.binary.gz','rb')","gzip.open('work/2992_iterated_cubic.binary.gz','rb')")
p=p.replace('2992','2994').replace("gzip.open('work/2994_iterated_cubic.binary.gz','rb')","gzip.open('work/2992_iterated_cubic.binary.gz','rb')")
p=p.replace('>240','>150')
# Save all four metadata components and check the native numerator roundtrip.
p=p.replace("codec.dump_element(stream,", "dump_localized(stream,")
pos=p.index('summary=save()')
p=p[:pos]+'''def dump_localized(stream,row,verify=True,context=None):
 packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5)
'''+p[pos:]
p=p.replace("'status':'EXACT_QQ_LAURENT_ITERATED_S_COLON_EXPLORATION'","'status':'EXACT_QQ_LOCALIZED_DLC_ITERATED_S_COLON_EXPLORATION','only_additional_parameter_units':['xi^2-4*eta','eta-xi+1','9*eta-2*xi^2-xi+1']")
Path('work/2994_DLC_localized_zero_module.py').write_text(p)
