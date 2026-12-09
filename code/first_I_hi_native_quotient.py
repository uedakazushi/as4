"""Bounded sparse bivariate arithmetic over native QQ(i)(T).

This is distinct from the abandoned SymPy rational-function evaluator.
Monomial degree8,parameterdegree100,100000terms,one million updates.
"""
import itertools


def gaussian_poly(B,coefficients):
    out=B.zero;T=B(B.parameters[0])
    import sympy as sp
    ii=B(sp.I)
    for j,(a,b)in enumerate(coefficients):out+=(B(sp.Rational(a))+ii*B(sp.Rational(b)))*T**j
    return out


def field_bounds(c):
    for p in[c.real,c.imag,c.den]:
        assert p.degrees()[0]<=100,'native parameterdegree100 gate'
        assert all(abs(int(a.numerator)).bit_length()<=40000 and int(a.denominator).bit_length()<=40000 for a in p.to_dict().values()),'native coefficient40000bit gate'


class Arithmetic:
    def __init__(self,B,basis):
        self.B=B;self.basis=basis;self.leads=[max(g,key=self.order)for g in basis];self.updates=0
    @staticmethod
    def order(m):return(sum(m),m[0])
    def bound(self,q):
        assert len(q)<=100000 and all(sum(m)<=8 for m in q),'native monomial/term gate'
        for c in q.values():field_bounds(c)
        return q
    def constant(self,c):
        c=self.B(c);return{(0,0):c}if c else{}
    def add(self,a,b):
        out=dict(a)
        for m,c in b.items():
            value=out.get(m,self.B.zero)+c;self.updates+=1;assert self.updates<=1000000
            if value:out[m]=value
            else:out.pop(m,None)
        return self.bound(out)
    def scale(self,a,c):
        c=self.B(c);return self.bound({m:x*c for m,x in a.items()if x*c})
    def sub(self,a,b):return self.add(a,self.scale(b,-1))
    def multiply(self,a,b):
        out={}
        for ma,ca in a.items():
            for mb,cb in b.items():
                m=tuple(x+y for x,y in zip(ma,mb));value=out.get(m,self.B.zero)+ca*cb;self.updates+=1;assert self.updates<=1000000
                if value:out[m]=value
                else:out.pop(m,None)
        return self.bound(out)
    def power(self,a,n):
        out=self.constant(1)
        for j in range(n):out=self.multiply(out,a)
        return out
    def normal_form(self,polynomial):
        work=dict(polynomial);rem={};weights=[{}for g in self.basis]
        while work:
            m=max(work,key=self.order);c=work[m];choice=next((j for j,l in enumerate(self.leads)if all(a>=b for a,b in zip(m,l))),None)
            if choice is None:rem[m]=c;del work[m];continue
            lead=self.leads[choice];shift=tuple(a-b for a,b in zip(m,lead));factor=c/self.basis[choice][lead];term={shift:factor}
            weights[choice]=self.add(weights[choice],term);work=self.sub(work,self.multiply(term,self.basis[choice]))
        assert self.add(rem,self.sum(self.multiply(a,b)for a,b in zip(weights,self.basis)))==polynomial,'native normal-form positive identity'
        return rem,weights
    def sum(self,values):
        out={}
        for value in values:out=self.add(out,value)
        return out
    def derivative(self,p,letter):
        out={}
        for m,c in p.items():
            if m[letter]:n=list(m);n[letter]-=1;out[tuple(n)]=c*m[letter]
        return out
    def standard_monomials(self):
        ns=min(m[0]for m in self.leads if m[1]==0);nu=min(m[1]for m in self.leads if m[0]==0);assert ns<=8 and nu<=8
        out=[(a,b)for a in range(ns)for b in range(nu)if not any(a>=x and b>=y for x,y in self.leads)];assert len(out)==4
        return out


def determinant(B,matrix):
    n=len(matrix);out=B.zero
    for pm in itertools.permutations(range(n)):
        value=B.one
        for j,k in enumerate(pm):
            if not matrix[j][k]:value=B.zero;break
            value*=matrix[j][k]
        if sum(pm[i]>pm[j]for i in range(n)for j in range(i+1,n))%2:value=-value
        out+=value
    field_bounds(out);return out


def solve(B,matrix,rhs):
    n=len(matrix);A=[row[:]+[c]for row,c in zip(matrix,rhs)]
    for k in range(n):
        hit=next(j for j in range(k,n)if A[j][k]);A[k],A[hit]=A[hit],A[k];iv=B.one/A[k][k];A[k]=[c*iv for c in A[k]]
        for j in range(n):
            if j!=k and A[j][k]:c=A[j][k];A[j]=[x-c*y for x,y in zip(A[j],A[k])]
        for row in A:
            for c in row:field_bounds(c)
    result=[row[-1]for row in A];assert all(sum((a*b for a,b in zip(row,result)),B.zero)==c for row,c in zip(matrix,rhs))
    return result


def encode_field(c):
    def poly(p):
        data=p.to_dict();return[str(data.get((j,),0))for j in range(max((m[0]for m in data),default=-1)+1)]
    return{'real':poly(c.real),'imag':poly(c.imag),'den':poly(c.den)}


def encode_polynomial(p):return[[list(m),encode_field(c)]for m,c in sorted(p.items())]
