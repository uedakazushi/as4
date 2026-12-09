"""New two-parameter monogenic quartic quotient of the remaining conics.

600s/2GiB,120s stages;both h/t degree100,40000bits,1m products.
This is not the retained one-parameter quartic-algebra implementation.
"""
import itertools,json,resource,signal,time
import sympy as sp
from first_I_diagonal_bounded_gaussian import Field,Element as BaseElement
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


class Quartic:
    def __init__(self,B,q):
        assert len(q)==5 and q[4]==B.one;self.base=B;self.q=q;self.multiplications=0;self.zero=Element(self,[B.zero]*4);self.one=Element(self,[B.one,B.zero,B.zero,B.zero]);self.generator=Element(self,[B.zero,B.one,B.zero,B.zero]);self.basis=[Element(self,[B(int(i==j))for j in range(4)])for i in range(4)]
    def __call__(self,v):
        if isinstance(v,Element):assert v.F is self;return v
        assert not isinstance(v,NativeQuadraticFraction),'explicit quadratic lift required';return Element(self,[self.base(v),self.base.zero,self.base.zero,self.base.zero])
    def from_poly(self,v):
        v=list(v)
        for k in range(len(v)-1,3,-1):
            a=v[k]
            if a:
                for j in range(4):v[k-4+j]-=a*self.q[j]
        return Element(self,(v+[self.base.zero]*4)[:4])
    def inverse(self,v):
        if not any(v.values[1:]):return self(self.base.one/v.values[0])
        M=list(map(list,zip(*[(v*b).values for b in self.basis])))
        def det(A):
            out=self.base.zero
            for pm in itertools.permutations(range(len(A))):
                x=self.base.one
                for i,j in enumerate(pm):x*=A[i][j]
                out+=(-1 if sum(pm[i]>pm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else 1)*x
            return out
        co=[(-1)**j*det([[M[i][k]for k in range(4)if k!=j]for i in range(1,4)])for j in range(4)];d=sum((M[0][j]*co[j]for j in range(4)),self.base.zero);assert d
        result=Element(self,[c/d for c in co]);assert v*result==self.one;return result


class Element:
    __slots__=('F','values')
    def __init__(self,F,values):assert len(values)==4;self.F=F;self.values=tuple(F.base(c)for c in values)
    def __bool__(self):return any(self.values)
    def __eq__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        return self.values==self.F(other).values
    def __neg__(self):return Element(self.F,[-c for c in self.values])
    def __add__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        other=self.F(other);return Element(self.F,[a+b for a,b in zip(self.values,other.values)])
    __radd__=__add__
    def __sub__(self,other):return self+-self.F(other)
    def __rsub__(self,other):return self.F(other)+-self
    def __mul__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        other=self.F(other);self.F.multiplications+=1;assert self.F.multiplications<=1000000;v=[self.F.base.zero]*7
        for i,a in enumerate(self.values):
            for j,b in enumerate(other.values):
                if a and b:v[i+j]+=a*b
        return self.F.from_poly(v)
    __rmul__=__mul__
    def __truediv__(self,other):return self*self.F.inverse(self.F(other))
    def __rtruediv__(self,other):return self.F(other)*self.F.inverse(self)
    def __pow__(self,n):
        if n<0:return self.F.inverse(self)**(-n)
        out=self.F.one;v=self
        while n:
            if n&1:out*=v
            n//=2
            if n:v*=v
        return out


def make():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));hh,tt=sp.symbols('h t');B=Field(hh,tt);h,t=B(hh),B(tt);old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');polys=[]
    for q in old['source_conics_after_exact_content_divisions']:
        row={}
        for m,co in q:
            value=B.zero
            for e,c in co:value+=B(sp.Rational(c))*h**e[0]*t**e[1]
            row[(m[0],m[2])]=value
        polys.append(row)
    a,d=[q.get((2,0),B.zero)for q in polys];bb=[[q.get((1,j),B.zero)for j in range(2)]for q in polys];cc=[[q.get((0,j),B.zero)for j in range(3)]for q in polys];L=[d*x-a*y for x,y in zip(*bb)];M=[d*x-a*y for x,y in zip(*cc)]
    def mul(p,q):
        out=[B.zero]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(q):out[i+j]+=x*y
        return out
    aa=mul(M,M);bm=mul(mul(bb[0],M),L);cl=mul(cc[0],mul(L,L));raw=[(a*x-y+z)/a for x,y,z in zip(aa,bm,cl)];lead=raw[-1];assert lead;q=[c/lead for c in raw];assert len(q)==5;C=Quartic(B,q);U=C.generator;hom=sum((q[k]*(-L[0])**k*L[1]**(4-k)for k in range(5)),B.zero);assert hom;H=[B.zero]*4
    for k in range(1,5):
        for j in range(k):H[k-1-j]+=q[k]*L[1]**(3-j)*(-L[0])**j
    invL=C.from_poly([-c/hom for c in H]);assert C.from_poly(L)*invL==C.one;S=-C.from_poly(M)*invL
    for q0 in polys:assert not sum((C(c)*S**i*U**j for(i,j),c in q0.items()),C.zero)
    report={'status':'EXACT_TWO_PARAMETER_MONOGENIC_QUARTIC_CONIC_ALGEBRA_NO_AS_CLAIM','quartic':[encode(c)for c in q],'S_image':[encode(c)for c in S.values],'linear_eliminant_coefficients':[encode(c)for c in L],'quadratic_eliminant_coefficients':[encode(c)for c in M],'linear_eliminant_homogenized_norm':encode(hom),'original_both_conics_zero_exact':True,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'algebra_products':C.multiplications};(ROOT/'work/first_I_diagonal_quadratic_monogenic_algebra_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True);return B,C,h,t,S,U,report


if __name__=='__main__':
    start=time.monotonic()
    try:make()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_monogenic_algebra_STOP.json').write_text(json.dumps({'status':'MONOGENIC_QUARTIC_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
