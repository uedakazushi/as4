"""Exact finite rank-eight norm probes for a two-parameter quartic/nil algebra."""
from flint import nmod_mat


class Finite:
    def __init__(self,E,h,t,p,imag):
        self.E,self.h,self.t,self.p,self.imag=E,h,t,p,imag;self.q=[self.base(c)for c in E.q];self.square=(t*t-4)%p;self.zero=(0,)*8;self.one=(1,)+(0,)*7;self.cache={}
    def base(self,c):
        p=self.p
        def ev(poly):return sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(self.h,int(m[0]),p)*pow(self.t,int(m[1]),p)for m,a in poly.to_dict().items())%p
        d=ev(c.den);assert d,'improper coefficient pole';return(ev(c.real)+self.imag*ev(c.imag))%p*pow(d,-1,p)%p
    def element(self,c):return tuple([self.base(v)for v in c.a.values]+[self.base(v)for v in c.b.values])
    def add(self,a,b):return tuple((x+y)%self.p for x,y in zip(a,b))
    def neg(self,a):return tuple(-x%self.p for x in a)
    def mul4(self,a,b):
        p=self.p;v=[0]*7
        for i,x in enumerate(a):
            for j,y in enumerate(b):v[i+j]=(v[i+j]+x*y)%p
        for k in range(6,3,-1):
            for j in range(4):v[k-4+j]=(v[k-4+j]-v[k]*self.q[j])%p
        return tuple(v[:4])
    def mul(self,a,b):
        p=self.p;ac,bd,ad,bc=self.mul4(a[:4],b[:4]),self.mul4(a[4:],b[4:]),self.mul4(a[:4],b[4:]),self.mul4(a[4:],b[:4]);return tuple((x+self.square*y)%p for x,y in zip(ac,bd))+tuple((x+y)%p for x,y in zip(ad,bc))
    def norm(self,a):
        if a in self.cache:return self.cache[a]
        cols=[self.mul(a,tuple(int(i==j)for i in range(8)))for j in range(8)];M=list(map(list,zip(*cols)));d=int(nmod_mat(M,self.p).det());self.cache[a]=d;return d
    def det(self,A):
        import itertools
        out=self.zero
        for pm in itertools.permutations(range(len(A))):
            v=self.one
            for i,j in enumerate(pm):v=self.mul(v,A[i][j])
            out=self.add(out,self.neg(v)if sum(pm[i]>pm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else v)
        return out
