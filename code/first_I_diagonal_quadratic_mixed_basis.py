"""Different coefficient basis (1,U,U^2,S),with every product reconstructed.

No monogenic-coordinate powers in later multiplication.600s/2GiB,
120s stages;unchanged returned h/t coordinate degree100/40000bits.
"""
import json,signal,time
from first_I_diagonal_quadratic_monogenic_algebra import make as monogenic
from first_I_primitive_tower_rows import encode
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT


class Algebra:
    def __init__(self,B,table,q):
        self.base,self.table,self.q=B,table,q;self.multiplications=0;self.zero=Element(self,[B.zero]*4);self.one=Element(self,[B.one,B.zero,B.zero,B.zero]);self.basis=[Element(self,[B(int(i==j))for j in range(4)])for i in range(4)];self.generator=self.basis[1]
    def __call__(self,c):
        if getattr(c,'F',None)is self:return c if isinstance(c,Element)else Element(self,c.values)
        assert not isinstance(c,NativeQuadraticFraction),'explicit quadratic lift';return Element(self,[self.base(c),self.base.zero,self.base.zero,self.base.zero])
    def inverse(self,c):
        assert not any(c.values[1:]),'use explicit scalar Cramer for nonbase inverse';return self(self.base.one/c.values[0])


class Element:
    __slots__=('F','values')
    def __init__(self,F,v):assert len(v)==4;self.F=F;self.values=tuple(F.base(c)for c in v)
    def __bool__(self):return any(self.values)
    def __eq__(self,c):
        if isinstance(c,NativeQuadraticFraction):return NotImplemented
        return self.values==self.F(c).values
    def __neg__(self):return Element(self.F,[-c for c in self.values])
    def __add__(self,c):
        if isinstance(c,NativeQuadraticFraction):return NotImplemented
        return Element(self.F,[a+b for a,b in zip(self.values,self.F(c).values)])
    __radd__=__add__
    def __sub__(self,c):return self+-self.F(c)
    def __rsub__(self,c):return self.F(c)+-self
    def __mul__(self,c):
        if isinstance(c,NativeQuadraticFraction):return NotImplemented
        c=self.F(c);E=self.F;E.multiplications+=1;assert E.multiplications<=1000000;out=[E.base.zero]*4
        for i,a in enumerate(self.values):
            if not a:continue
            for j,b in enumerate(c.values):
                if not b:continue
                v=a*b
                for k,t in enumerate(E.table[i][j]):
                    if t:out[k]+=v*t
        return Element(E,out)
    __rmul__=__mul__
    def __truediv__(self,c):return self*self.F.inverse(self.F(c))
    def __rtruediv__(self,c):return self.F(c)*self.F.inverse(self)
    def __pow__(self,k):
        if k<0:return self.F.inverse(self)**(-k)
        out=self.F.one;a=self
        while k:
            if k&1:out*=a
            k//=2
            if k:a*=a
        return out


def make():
    start=time.monotonic();B,old,h,t,S,U,parent=monogenic();s=list(S.values);assert s[3];basis=[old.one,U,U*U,S];table=[]
    def convert(c):
        x=c.values[3]/s[3];return[c.values[j]-x*s[j]for j in range(3)]+[x]
    for a in basis:
        row=[]
        for b in basis:
            product=a*b;co=convert(product);assert sum((old(c)*v for c,v in zip(co,basis)),old.zero)==product;row.append(co)
        table.append(row)
    E=Algebra(B,table,old.q);report={'status':'EXACT_REMAINING_QUARTIC_MIXED_BASIS_AND_ALL16_PRODUCT_RECONSTRUCTIONS','old_S_image':[encode(c)for c in s],'change_of_basis_determinant':encode(s[3]),'basis':['1','U','U^2','S'],'multiplication_table':[[[encode(c)for c in row]for row in rows]for rows in table],'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_quadratic_mixed_basis_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);return B,E,h,t,E.basis[3],E.basis[1],report


if __name__=='__main__':
    start=time.monotonic()
    try:make()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_mixed_basis_STOP.json').write_text(json.dumps({'status':'MIXED_QUARTIC_BASIS_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
