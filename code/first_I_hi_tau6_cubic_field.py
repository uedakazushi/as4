#!/usr/bin/env python3
"""Exact original T6 cubic component over QQ(i).

120s/2GiB,one million cubic products,constant Gaussian coefficient40000bits.
Only original conic/Pf/cyclic identities and declared arithmetic places
are checked here;AS sufficiency also needs the positive finite filtration.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from first_I_hi_native_quotient import field_bounds,determinant,encode_field


class CubicField:
    def __init__(self,B):
        self.base=B;self.f=[B(-(125+37*sp.I)/812),B((-392-313*sp.I)/406),B((415-311*sp.I)/406)];self.products=0
        self.zero=Cubic(self,[B.zero]*3);self.one=Cubic(self,[B.one,B.zero,B.zero]);self.generator=Cubic(self,[B.zero,B.one,B.zero])
    def __call__(self,value):
        if isinstance(value,Cubic):assert value.F is self;return value
        return Cubic(self,[self.base(value),self.base.zero,self.base.zero])


class Cubic:
    __slots__=('F','v')
    def __init__(self,F,v):
        self.F=F;self.v=tuple(F.base(c)for c in v);assert len(self.v)==3
        for c in self.v:field_bounds(c);assert all(p.degrees()[0]<=0 for p in[c.real,c.imag,c.den])
    def __bool__(self):return any(self.v)
    def __eq__(self,other):return self.v==self.F(other).v
    def __neg__(self):return Cubic(self.F,[-c for c in self.v])
    def __add__(self,other):other=self.F(other);return Cubic(self.F,[a+b for a,b in zip(self.v,other.v)])
    __radd__=__add__
    def __sub__(self,other):return self+-self.F(other)
    def __rsub__(self,other):return self.F(other)+-self
    def __mul__(self,other):
        other=self.F(other);F=self.F;F.products+=1;assert F.products<=1000000;v=[F.base.zero]*5
        for j,a in enumerate(self.v):
            for k,b in enumerate(other.v):v[j+k]+=a*b
        for d in[4,3]:
            c=v[d]
            for j,f in enumerate(F.f):v[d-3+j]-=c*f
        return Cubic(F,v[:3])
    __rmul__=__mul__
    def __pow__(self,n):
        assert 0<=n<=12;out=self.F.one
        for j in range(n):out*=self
        return out


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);K=CubicField(B);S=K.generator;ii=K(B(sp.I));U=K(B((-637+476*sp.I)/1780))*S**3+K(B((431-58*sp.I)/1780))*S**2+K(B((414-5977*sp.I)/3560))*S+K(B((147-726*sp.I)/3560))
    p,ps,pu=linear_frame(B);C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,pu)])
    def ev(c):
        def poly(q):return sum((a*fmpq(6)**int(m[0])for m,a in q.to_dict().items()),fmpq(0))
        den=poly(c.den);assert den
        return GaussianMultivariateFraction(B,B.context.constant(poly(c.real)/den),B.context.constant(poly(c.imag)/den),B.polynomial_one)
    special=lambda A,D,E:[[K(ev(a))+K(ev(b-a))*S+K(ev(c-a))*U for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(A,D,E)]
    C,W=special(C0,Cs,Cu),special(W0,Ws,Wu)
    parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz')
    for table in parent['all_closed_conic_cover']['conics_monomial_coefficient_tables']:
        q=K.zero
        for rec in table:
            coeff=sum((B(sp.Rational(a)+sp.I*sp.Rational(b))*6**j for j,(a,b)in enumerate(rec['coefficient'])),B.zero);q+=K(coeff)*S**rec['monomial'][0]*U**rec['monomial'][1]
        assert not q
    @functools.lru_cache(None)
    def pf(ix):
        if not ix:return K.one
        return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
    P=pf(tuple(range(6)));assert P and all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2))
    for word in itertools.product(range(4),repeat=4):
        cyc=word[-1:]+word[:-1];assert W[4*word[0]+word[1]][4*word[2]+word[3]]==ii*W[4*cyc[0]+cyc[1]][4*cyc[2]+cyc[3]]
    normcolumns=[(P*S**j).v for j in range(3)];np=determinant(B,list(map(list,zip(*normcolumns))));assert np
    def reduceB(c,p,im):
        def scalar(p0):
            a=fmpq(p0.to_dict().get((0,),0));assert int(a.denominator)%p
            return int(a.numerator)*pow(int(a.denominator),-1,p)%p
        den=scalar(c.den);assert den
        return(scalar(c.real)+im*scalar(c.imag))*pow(den,-1,p)%p
    # Cubic irreducibility over QQ(i) is proved at the Gaussian prime i=5,p13.
    coefficients=[reduceB(c,13,5)for c in K.f]+[1];values=[sum(c*pow(s,j,13)for j,c in enumerate(coefficients))%13 for s in range(13)];assert all(values)
    prime,im,sv=73,27,48;assert(im*im+1)%prime==0;assert(sum(reduceB(c,prime,im)*pow(sv,j,prime)for j,c in enumerate(K.f))+pow(sv,3,prime))%prime==0
    def residue(c):return sum(reduceB(v,prime,im)*pow(sv,j,prime)for j,v in enumerate(c.v))%prime
    assert residue(P)
    derv=(3*sv**2+2*reduceB(K.f[2],prime,im)*sv+reduceB(K.f[1],prime,im))%prime;assert derv
    ss0=B((1-sp.I)/2);assert ss0**3+K.f[2]*ss0**2+K.f[1]*ss0+K.f[0]
    enc=lambda c:[encode_field(v)for v in c.v]
    report={'status':'TAU6_ORIGINAL_CUBIC_COMPONENT_IRREDUCIBLE_PUNIT_AND_73_INTEGRAL','monic_cubic_coefficients_QQi':[encode_field(c)for c in K.f]+[encode_field(B.one)],'U_polynomial_map':enc(U),'all_original_conics_and15_border_Pf_zero':True,'all256_original_cyclic_entries_exact':True,'main_P':enc(P),'main_P_norm':encode_field(np),'irreducibility_prime':13,'irreducibility_i_residue':5,'full13_cubic_values_nonzero':values,'place':{'prime':prime,'i':im,'s':sv,'u':residue(U),'monic_cubic_derivative':derv},'actual_original_finite_tensor':[[residue(c)for c in row]for row in W],'all_original_formal_cubic_field_tensor':[[enc(c)for c in row]for row in W],'all_Gaussianpoint_vs_cubicpoint_disjoint':True,'cubic_products':K.products,'limits':['FiniteKoszul positive seed and DVR/bar proof are required for AS sufficiency.']}
    signal.alarm(0);print(report['status'],'place',report['place'],'products',K.products,'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_tau6_cubic_field.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
