"""Bounded scalar3-Cramer plus-nil kernel on the rational two-parameter cover.

Discovery only; all returned kernel coordinates must pass100/40000bits.
Scalar construction/zero identities retain1600/250000bits,120s stages,
600s whole/2GiB. No AS inference from the finite guide.
"""
import functools,itertools,json,signal,time
import sympy as sp
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_quartic_tensor import construct
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element,det
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run(chart=0):
    start=time.monotonic();B,E,h,u,n,t,Y,v,C,R,W,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[lift(c)for c in E.q]);convert=lambda c:Element(G,[lift(x)for x in c.values]);RR=[[convert(c)for c in row]for row in R];vv=[G.zero,G.one,G(lift(-1/u)),G.zero];zero,one=G.zero,G.one;total=lambda xs:sum(xs,zero);M=[[total(RR[k][4*b+c]*vv[c]for c in range(4))for b in range(4)]for k in range(6)];assert all(not total(a*b for a,b in zip(row,vv))for row in M);p=1009;im=469;hv,uv=2,3
    def sample(c):
        def base(b):
            ev=lambda pol:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(hv,int(m[0]),p)*pow(uv,int(m[1]),p)for m,a in pol.to_dict().items())%p
            d=ev(b.den);assert d;return(ev(b.real)+im*ev(b.imag))*pow(d,-1,p)%p
        return[base(x)for x in c.values]
    q=[sample(G(c))[0]for c in G.q]
    def mul(a,b):
        out=[0]*7
        for i,x in enumerate(a):
            for j,y in enumerate(b):out[i+j]=(out[i+j]+x*y)%p
        for k in [6,5,4]:
            for j in range(4):out[k-4+j]=(out[k-4+j]-out[k]*q[j])%p
        return out[:4]
    def finite_det(A):
        out=[0]*4
        for perm in itertools.permutations(range(len(A))):
            z=[1,0,0,0]
            for i,j in enumerate(perm):z=mul(z,A[i][j])
            sign=-1 if sum(perm[i]>perm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else 1;out=[(a+sign*b)%p for a,b in zip(out,z)]
        return out
    def finite_unit(c):return int(nmod_mat(list(map(list,zip(*[mul(c,[int(i==j)for i in range(4)])for j in range(4)]))),p).det())
    order=list(range(6));order=order[chart%6:]+order[:chart%6];ix=next(rows for rows in itertools.combinations(order,3)if finite_unit(finite_det([[sample(M[i][j])for j in[0,2,3]]for i in rows])));A=[[M[i][j]for j in[0,2,3]]for i in ix];D=det(A,G);pv,scale=primitive(dict(enumerate(D.values)),K);PP=Element(G,[pv[j]for j in range(4)]);print('TWO_PARAMETER_PLUS_NIL_SCALAR3_PIVOT',ix,'degrees',K.max_degrees,'seconds',time.monotonic()-start,flush=True);stage();Di=G.inverse(PP)/scale;assert D*Di==one;ann=[]
    for free in range(6):
        if free in ix:continue
        row=[zero]*6;row[free]=one
        for j,index in enumerate(ix):AA=[r[:]for r in A];AA[j]=[M[free][k]for k in[0,2,3]];row[index]=-det(AA,G)*Di
        ann.append(row)
    assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));print('TWO_PARAMETER_PLUS_NIL_ALL_KERNEL_PRODUCTS_SCALAR_EXACT','degrees',K.max_degrees,'seconds',time.monotonic()-start,flush=True)
    def returned(c):return B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))
    native=[[Element(E,[returned(c)for c in x.values])for x in row]for row in ann];enc=lambda c:[encode(x)for x in c.values];report={'status':'EXACT_TWO_PARAMETER_PLUS_NIL_THREE_FREE_CRAMER_KERNELS_ONLY_NO_AS_CLAIM','chart':chart,'source':source,'proper_finite_guide':{'p':p,'i':im,'h':hv,'u':uv,'three_source_rows':list(ix)},'ann':[[enc(c)for c in row]for row in native],'all3x4_actual_kernel_products_exact':True,'nonconstant_quartic_coefficient_count':sum(bool(c)for row in native for x in row for c in x.values[1:]),'accepted_degrees':B.max_degrees,'scalar_max_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_remaining_rational_nil_plus_kernel_chart{chart}.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'accepted',B.max_degrees,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,h,u,n,t,R,W,native,report


if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 0)
