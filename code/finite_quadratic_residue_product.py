"""Exact products over F_p[sqrt(delta)] for positive local unit certificates."""
class QuadFinite:
 def __init__(self,p,delta):self.p,self.delta=p,delta;self.zero=QElt(self,0,0);self.one=QElt(self,1,0)
 def __call__(self,v):
  if isinstance(v,QElt):assert v.F is self;return v
  return QElt(self,int(v),0)
 def pair(self,a,b):return QElt(self,a,b)
class QElt:
 __slots__=('F','a','b')
 def __init__(self,F,a,b):self.F,self.a,self.b=F,int(a)%F.p,int(b)%F.p
 def __bool__(self):return bool(self.a or self.b)
 def __eq__(self,v):v=self.F(v);return self.a==v.a and self.b==v.b
 def __neg__(self):return self.F.pair(-self.a,-self.b)
 def __add__(self,v):v=self.F(v);return self.F.pair(self.a+v.a,self.b+v.b)
 __radd__=__add__
 def __sub__(self,v):return self+-self.F(v)
 def __rsub__(self,v):return self.F(v)+-self
 def __mul__(self,v):v=self.F(v);return self.F.pair(self.a*v.a+self.F.delta*self.b*v.b,self.a*v.b+self.b*v.a)
 __rmul__=__mul__
 def norm(self):return(self.a*self.a-self.F.delta*self.b*self.b)%self.F.p
 def __truediv__(self,v):
  v=self.F(v);n=v.norm()
  if not n:raise ZeroDivisionError('finite quadratic zero')
  return self*self.F.pair(v.a,-v.b)*pow(n,-1,self.F.p)
 def __rtruediv__(self,v):return self.F(v)/self
 def __pow__(self,n):
  if n<0:return(self.F.one/self)**(-n)
  out=self.F.one;x=self
  while n:
   if n&1:out*=x
   n//=2
   if n:x*=x
  return out
class Product:
 def __init__(self,base,n):self.base,self.n=base,n;self.zero=Elt(self,(base.zero,)*n);self.one=Elt(self,(base.one,)*n)
 def __call__(self,v):
  if isinstance(v,Elt):assert v.F is self;return v
  return Elt(self,(self.base(v),)*self.n)
 def vec(self,vs):return Elt(self,tuple(self.base(v)for v in vs))
class Elt:
 __slots__=('F','v')
 def __init__(self,F,v):assert len(v)==F.n;self.F,self.v=F,v
 def __bool__(self):return any(self.v)
 def __eq__(self,v):return self.v==self.F(v).v
 def __neg__(self):return Elt(self.F,tuple(-a for a in self.v))
 def __add__(self,v):v=self.F(v);return Elt(self.F,tuple(a+b for a,b in zip(self.v,v.v)))
 __radd__=__add__
 def __sub__(self,v):return self+-self.F(v)
 def __rsub__(self,v):return self.F(v)+-self
 def __mul__(self,v):v=self.F(v);return Elt(self.F,tuple(a*b for a,b in zip(self.v,v.v)))
 __rmul__=__mul__
 def __truediv__(self,v):v=self.F(v);return Elt(self.F,tuple(a/b for a,b in zip(self.v,v.v)))
 def __rtruediv__(self,v):return self.F(v)/self
 def __pow__(self,n):return Elt(self.F,tuple(a**n for a in self.v))
 def norm(self):
  r=self.F.base.one
  for a in self.v:r*=a
  return r.norm()
def quadratic_pivot_certificate():
 import inspect
 from apolar_finite_filtration_basis_trace import certify
 source=inspect.getsource(certify);a=source.index('    def pivot_columns(');b=source.index('    def gauss_inverse(',a)
 new='''    def pivot_columns(rows,ncols):
        data=[list(map(sample,row))for row in rows];pivot=0;columns=[]
        order=(reversed(range(ncols))if pivot_priority=="reverse"else([1,0]+list(range(2,ncols))if pivot_priority=="swap_first_two"and ncols>1 else range(ncols)))
        for col in order:
            choice=next((j for j in range(pivot,len(data))if data[j][col]),None)
            if choice is None:continue
            data[pivot],data[choice]=data[choice],data[pivot];iv=1/data[pivot][col];data[pivot]=[x*iv for x in data[pivot]]
            for row in range(len(data)):
                if row==pivot:continue
                co=data[row][col]
                if co:data[row]=[a-co*b for a,b in zip(data[row],data[pivot])]
            columns.append(col);pivot+=1
            if pivot==len(data):break
        return columns
'''
 ns=dict(certify.__globals__);exec(source[:a]+new+source[b:],ns);return ns['certify']
