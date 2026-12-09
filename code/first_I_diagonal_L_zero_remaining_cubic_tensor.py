"""Positive L0 remaining cubic in a global P-linear chart; no AS claim.

120s per stage/600s whole,2GiB; inherited field degree100/40000bits.
The original conics and original tensor are reconstructed, not sampled.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from first_I_reflected_regular_points import ROOT,archive
from first_I_primitive_tower_rows import encode


class Algebra:
    def __init__(self,B,q):
        self.base=B;self.q=tuple(q);self.d=len(q)-1;assert q[-1]==B.one
        self.zero=Element(self,[B.zero]*self.d);self.one=Element(self,[B.one]+[B.zero]*(self.d-1));self.generator=Element(self,[B.zero,B.one]+[B.zero]*(self.d-2));self.basis=[Element(self,[B(int(i==j))for j in range(self.d)])for i in range(self.d)];self.products=0
    def __call__(self,c):
        if isinstance(c,Element):assert c.F is self;return c
        return Element(self,[self.base(c)]+[self.base.zero]*(self.d-1))
    def from_poly(self,p):
        p=list(p)
        for k in range(len(p)-1,self.d-1,-1):
            if p[k]:
                for j in range(self.d):p[k-self.d+j]-=p[k]*self.q[j]
        return Element(self,(p+[self.base.zero]*self.d)[:self.d])
    def inverse(self,c):
        c=self(c)
        if not any(c.values[1:]):return self(self.base.one/c.values[0])
        M=list(map(list,zip(*[(c*b).values for b in self.basis])));co=[(-1)**j*det([[M[i][k]for k in range(self.d)if k!=j]for i in range(1,self.d)],self.base)for j in range(self.d)];d=sum((M[0][j]*co[j]for j in range(self.d)),self.base.zero);assert d,'nonunit coefficient';out=Element(self,[x/d for x in co]);assert c*out==self.one;return out


class Element:
    __slots__=('F','values')
    def __init__(self,F,v):assert len(v)==F.d;self.F=F;self.values=tuple(F.base(x)for x in v)
    def __bool__(self):return any(self.values)
    def __eq__(self,c):return self.values==self.F(c).values
    def __add__(self,c):return Element(self.F,[x+y for x,y in zip(self.values,self.F(c).values)])
    __radd__=__add__
    def __neg__(self):return Element(self.F,[-x for x in self.values])
    def __sub__(self,c):return self+-self.F(c)
    def __rsub__(self,c):return self.F(c)+-self
    def __mul__(self,c):
        c=self.F(c);self.F.products+=1;assert self.F.products<=1000000
        p=[self.F.base.zero]*(2*self.F.d-1)
        for i,x in enumerate(self.values):
            for j,y in enumerate(c.values):
                if x and y:p[i+j]+=x*y
        return self.F.from_poly(p)
    __rmul__=__mul__
    def __truediv__(self,c):return self*self.F.inverse(c)
    def __rtruediv__(self,c):return self.F(c)*self.F.inverse(self)
    def __pow__(self,k):
        if k<0:return self.F.inverse(self)**(-k)
        a=self.F.one;b=self
        while k:
            if k%2:a*=b
            k//=2
            if k:b*=b
        return a


def det(A,F):
    out=F.one if not A else F.zero
    for pm in itertools.permutations(range(len(A)))if A else []:
        term=F.one
        for i,j in enumerate(pm):term*=A[i][j]
        out+=(-1 if sum(pm[i]>pm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else 1)*term
    return out


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));us=sp.Symbol('u');B=Field(us);u=B(us);h=u*u;t=u+1/u;T=t*t;n=T-1
    # z=(h-1)^2 F/(u ell).  ell is normalized to (h-1)^2/u.
    qraw=[T**3-2*T*T+9*T+8,4*T*(T*T+T+2),4*T*(2*T*T-1),4*T*T*(T-1)]
    E=Algebra(B,[x/qraw[-1]for x in qraw]);z=E.generator;one,zero=E.one,E.zero;ell0=(h-1)**2/u;old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz')
    # Two original conics evaluated at S=(ell0-h^2*t*z+2*h^2*U)/((h-1)^2*(h+1)).
    # Keep U polynomial and perform a single exact linear elimination over E.
    def mul(a,b):
        c=[zero]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):c[i+j]+=x*y
        return c
    sc=[(E(ell0)-E(h*h*t)*z)/((h-1)**2*(h+1)),E(2*h*h/((h-1)**2*(h+1)))];polys=[]
    for co in old['source_conics_after_exact_content_divisions']:
        out=[zero]*3
        for (a,b,c),terms in co:
            scalar=sum((B(sp.Rational(x))*h**i*t**j for(i,j),x in terms),B.zero);poly=[one]
            for k in range(a):poly=mul(poly,sc)
            poly=[zero]*c+[x*z**b*scalar for x in poly]
            for j,x in enumerate(poly):out[j]+=x
        polys.append(out)
    a,b=polys;L=[b[2]*a[j]-a[2]*b[j]for j in range(2)];U=-L[0]/L[1];S=sc[0]+sc[1]*U
    assert all(not sum((c*U**j for j,c in enumerate(q)),zero)for q in polys)
    assert E((h-1)**2*(h+1))*S+E(h*h*t)*z-E(2*h*h)*U==E(ell0)
    print('L0_CUBIC_ORIGINAL_CONICS',time.monotonic()-start,'degrees',B.max_degrees,flush=True);signal.alarm(120)
    frame=old['pole_free_original_marker_plane'];values=[E(h),E(t),S,z,U]
    def ev(lit):
        out=zero
        for m,c in lit:
            term=E(B(sp.Rational(c)))
            for v,e in zip(values,m):
                if e:term*=v**e
            out+=term
        return out
    den=ev(frame['common_denominator']);v=[ev(c)/den for c in frame['top_coordinate_numerators']];assert v[4]==S and v[5]==z and E(t)*v[5]-v[6]==U
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def parameter(text):return sum((E(B(sp.Rational(str(c))))*E(n)**int(m[0]+m[1])*E(t)**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((parameter(text)*a for text,a in zip(row,v)),zero);C[j][i]=-C[i][j]
    ff=[[zero]*16 for _ in range(12)];ii=E(B(sp.I));specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,E(n)),(2,E(n)/2),(8,E(n)/2),(6,E(t)/2),(9,E(t)/2)]]
    for i,row in enumerate(specs):
        for j,c in row:ff[i][j]=c
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[i][4*a+b]=ii;ff[i][4*b+a]=-ii
    FC=[[sum((ff[r][word]*C[r][j]for r in range(12)if ff[r][word]),zero)for j in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];W=[[sum((FC[a][r]*ff[r][b]for r in range(12)if ff[r][b]),zero)for b in range(16)]for a in range(16)];co=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));Pi=one/P;assert P*Pi==one
    report={'status':'EXACT_L_ZERO_REMAINING_GLOBAL_PUNIT_CUBIC_ORIGINAL_TENSOR_NO_AS_CLAIM','normalization':'h=u^2,t=u+1/u,T=t^2,n=T-1,ell=(h-1)^2/u,z=(h-1)^2 F/(u ell)','cubic_raw_coefficients':[encode(c)for c in qraw],'q':[encode(c)for c in E.q],'linear_U_eliminant':[[encode(c)for c in x.values]for x in L],'linear_U_coefficient_inverse':[encode(c)for c in (one/L[1]).values],'S':[encode(c)for c in S.values],'F':[encode(c)for c in z.values],'U':[encode(c)for c in U.values],'top':[[encode(c)for c in a.values]for a in v],'P':[encode(c)for c in P.values],'P_inverse':[encode(c)for c in Pi.values],'both_original_conics_and_all256_cyclic_coefficients_exact':True,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'algebra_products':E.products}
    (ROOT/'work/first_I_diagonal_L_zero_remaining_cubic_tensor.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-start,'degrees',B.max_degrees,flush=True);return B,E,u,h,t,T,n,S,z,U,v,C,R,W,P,report


if __name__=='__main__':construct()
