"""Small exact finite field towers;no enumeration of projective spaces."""
from flint import fmpq,nmod_mat


class FiniteField:
    zero=0;one=1
    def power(self,a,n):
        result=1
        while n:
            if n&1:result=self.mul(result,a)
            a=self.mul(a,a);n//=2
        return result
    def sqrt(self,a):
        if not a:return 0
        q=self.order
        if self.power(a,(q-1)//2)!=1:return None
        odd=q-1;s=0
        while odd%2==0:odd//=2;s+=1
        if s==1:return self.power(a,(q+1)//4)
        candidates=range(1,min(q,257))if not hasattr(self,'base')else[b*self.base.order+c for b in range(16)for c in range(16)if b*self.base.order+c<q]
        z=next((z for z in candidates if z and self.power(z,(q-1)//2)==self.neg(1)),None)
        assert z is not None,'bounded256 nonsquare candidates'
        c=self.power(z,odd);x=self.power(a,(odd+1)//2);t=self.power(a,odd);m=s
        while t!=1:
            value=t;i=0
            while value!=1 and i<m:value=self.mul(value,value);i+=1
            assert 0<i<m
            b=self.power(c,2**(m-i-1));x=self.mul(x,b);c=self.mul(b,b);t=self.mul(t,c);m=i
        assert self.mul(x,x)==a
        return x
    def sub(self,a,b):return self.add(a,self.neg(b))
    def scalar(self,c):
        c=fmpq(c);assert int(c.denominator)%self.p
        return int(c.numerator)%self.p*pow(int(c.denominator),-1,self.p)%self.p
    def rref(self,rows):
        A=[row[:]for row in rows];n=len(A[0])if A else 0;k=0;piv=[]
        for col in range(n):
            hit=next((j for j in range(k,len(A))if A[j][col]),None)
            if hit is None:continue
            A[k],A[hit]=A[hit],A[k];iv=self.inv(A[k][col]);A[k]=[self.mul(c,iv)for c in A[k]]
            for j in range(len(A)):
                if j!=k and A[j][col]:c=A[j][col];A[j]=[self.sub(x,self.mul(c,y))for x,y in zip(A[j],A[k])]
            piv.append(col);k+=1
            if k==len(A):break
        return A,k,piv
    def matmul(self,A,B):
        out=[]
        for row in A:
            rr=[]
            for j in range(len(B[0])):
                value=0
                for a,b in zip(row,[r[j]for r in B]):value=self.add(value,self.mul(a,b))
                rr.append(value)
            out.append(rr)
        return out


class PrimeField(FiniteField):
    def __init__(self,p):self.p=p;self.order=p;self.tower=[]
    def add(self,a,b):return(a+b)%self.p
    def neg(self,a):return-a%self.p
    def mul(self,a,b):return a*b%self.p
    def inv(self,a):assert a;return pow(a,-1,self.p)
    def rref(self,rows):
        if not rows:return[],0,[]
        if not rows[0]:return rows[:],0,[]
        A,r=nmod_mat(rows,self.p).rref();piv=[next(j for j in range(A.ncols())if A[i,j])for i in range(r)]
        return [[int(A[i,j])for j in range(A.ncols())]for i in range(A.nrows())],r,piv


class QuadraticField(FiniteField):
    def __init__(self,base,square):
        assert square and base.power(square,(base.order-1)//2)==base.neg(1)
        self.base=base;self.square=square;self.p=base.p;self.order=base.order**2
        self.generator=base.order;self.tower=base.tower+[{'base_order':base.order,'square':square}]
    def add(self,a,b):
        q=self.base.order
        return self.base.add(a%q,b%q)+q*self.base.add(a//q,b//q)
    def neg(self,a):
        q=self.base.order
        return self.base.neg(a%q)+q*self.base.neg(a//q)
    def mul(self,a,b):
        q=self.base.order;F=self.base;x,y=a%q,a//q;u,v=b%q,b//q
        return F.add(F.mul(x,u),F.mul(self.square,F.mul(y,v)))+q*F.add(F.mul(x,v),F.mul(y,u))
    def inv(self,a):
        assert a;q=self.base.order;F=self.base;x,y=a%q,a//q;n=F.sub(F.mul(x,x),F.mul(self.square,F.mul(y,y)));iv=F.inv(n)
        result=F.mul(x,iv)+q*F.neg(F.mul(y,iv));assert self.mul(a,result)==1
        return result


def extend_for_sqrt(F,a):
    root=F.sqrt(a)
    if root is not None:return F,root
    G=QuadraticField(F,a);return G,G.generator
