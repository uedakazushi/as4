"""Small prime polynomial fields with explicit degree<=4 Rabin verification."""
from flint import nmod_poly
from finite_quadratic_field_tower import FiniteField


class PolynomialField(FiniteField):
    def __init__(self,p,coeffs):
        self.p=p;self.f=nmod_poly(coeffs,p);self.degree=self.f.degree();assert self.degree in(2,4)and int(self.f[self.degree])==1;self.order=p**self.degree;self.tower=[{'kind':'irreducible_prime_polynomial','prime':p,'degree':self.degree,'modulus':list(map(int,self.f.coeffs()))}];self.cache={};x=nmod_poly([0,1],p);assert x.pow_mod(p**self.degree,self.f)==x%self.f;assert(x.pow_mod(p**(self.degree//2),self.f)-x).gcd(self.f).degree()==0
    def digits(self,a):
        out=[]
        for _ in range(self.degree):out.append(a%self.p);a//=self.p
        assert not a;return out
    def number(self,c):return sum(int(a)%self.p*self.p**j for j,a in enumerate(c))
    def add(self,a,b):return self.number([(x+y)%self.p for x,y in zip(self.digits(a),self.digits(b))])
    def neg(self,a):return self.number([-x%self.p for x in self.digits(a)])
    def mul(self,a,b):
        if not a or not b:return 0
        p=self.p;aa,bb=self.digits(a),self.digits(b);v=[0]*(2*self.degree-1)
        for i,x in enumerate(aa):
            for j,y in enumerate(bb):v[i+j]=(v[i+j]+x*y)%p
        for k in range(len(v)-1,self.degree-1,-1):
            for j in range(self.degree):v[k-self.degree+j]=(v[k-self.degree+j]-v[k]*int(self.f[j]))%p
        return self.number(v[:self.degree])
    def inv(self,a):
        assert a
        if a in self.cache:return self.cache[a]
        g,u,v=nmod_poly(self.digits(a),self.p).xgcd(self.f);assert g.degree()==0;z=(u*pow(int(g[0]),-1,self.p))%self.f;out=self.number(z.coeffs());assert self.mul(a,out)==1
        if len(self.cache)<10000:self.cache[a]=out
        return out
