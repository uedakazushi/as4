"""Finite replay of indexed rank-eight multiplication determinants.

No symbolic norm is expanded. The norm itself is the explicitly indexed
matrix determinant in the finite free quadratic tower, not a guessed factor.
"""
from flint import nmod_mat


def witness(B,F,E,Q,value,n,t,p,imag):
    def poly(v):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(n,int(m[0]),p)*pow(t,int(m[1]),p)for m,c in v.to_dict().items())%p
    def ev(c):
        if hasattr(c,'raw'):
            d=poly(c.den);assert d,'improper coefficient denominator';return(poly(c.real)+imag*poly(c.imag))%p*pow(d,-1,p)%p
        return(ev(c.a),ev(c.b))
    squares=[ev(F.square),ev(E.square),ev(Q.square)]
    def z(l):return 0 if l==0 else(z(l-1),z(l-1))
    def o(l):return 1 if l==0 else(o(l-1),z(l-1))
    def add(a,b,l):return(a+b)%p if l==0 else(add(a[0],b[0],l-1),add(a[1],b[1],l-1))
    def neg(a,l):return-a%p if l==0 else(neg(a[0],l-1),neg(a[1],l-1))
    def mul(a,b,l):
        if l==0:return a*b%p
        ac=mul(a[0],b[0],l-1);bd=mul(a[1],b[1],l-1);ad=mul(a[0],b[1],l-1);bc=mul(a[1],b[0],l-1)
        return(add(ac,mul(squares[l-1],bd,l-1),l-1),add(ad,bc,l-1))
    def norm(a,l):
        if l==0:return a
        out=add(mul(a[0],a[0],l-1),neg(mul(squares[l-1],mul(a[1],a[1],l-1),l-1),l-1),l-1);return norm(out,l-1)
    def flatten(a,l):return[a]if l==0 else flatten(a[0],l-1)+flatten(a[1],l-1)
    def basis(j,l):
        if l==0:return int(j==0)
        k=1<<(l-1);return(basis(j,l-1),z(l-1))if j<k else(z(l-1),basis(j-k,l-1))
    v=ev(value);columns=[flatten(mul(v,basis(j,3),3),3)for j in range(8)];M=list(map(list,zip(*columns)));d=int(nmod_mat(M,p).det());assert d==norm(v,3)
    return{'p':p,'n':n,'t':t,'i':imag,'multiplication_matrix':M,'determinant':d,'recursive_quadratic_norm_agrees':True}
