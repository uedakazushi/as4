"""Actual source planes/pairings on L0 remaining cubic, no closed AS adoption.

120s stages/600s total/2GiB; inherited degree100/40000bits/1m products.
No generic all-four-Punit coefficient inverse is specialized to L0.
"""
import itertools,json,signal,time
from first_I_diagonal_L_zero_remaining_cubic_tensor import construct,det,Element
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(chart=0,sign=1):
    assert sign in(-1,1)
    start=time.monotonic();B,E,u,h,t,T,n,S,z,U,v,C,R,W,P,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();zero,one=E.zero,E.one;total=lambda xs:sum(xs,zero)
    up=[zero,one,E(-1/u),zero];um=[zero,one,E(-u),zero];eu=[one,zero,E(-1-1/(u*u)),E(1/u)];em=[one,zero,E(-1-1/(u*u)),E(1/u**3)]
    if sign==-1:up,um,eu,em=um,up,em,eu
    def mu(x):return[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)]
    def prim(xs):
        # Clear denominators and the common polynomial content in all cubic coordinates.
        from flint import fmpq_mpoly
        ds=[c.den for x in xs for c in x.values];d=B.context.constant(1)
        for q in ds:d=d*(q//d.gcd(q))
        cs=[p*(d//c.den)for x in xs for c in x.values for p in[c.real,c.imag]];g=B.context.constant(0)
        for c in cs:g=g.gcd(c)
        if g:g=g/g.leading_coefficient()
        from exact_gaussian_multivariate_function import GaussianMultivariateFraction
        from first_I_diagonal_bounded_gaussian import Element as BaseElement
        out=[];i=0
        for x in xs:
            co=[]
            for c in x.values:
                re,im=cs[i],cs[i+1];i+=2;co.append(BaseElement(B,GaussianMultivariateFraction(B.native,re//g,im//g,B.context.constant(1))))
            out.append(Element(E,co))
        return out
    # Only finite proper values choose a chart; every asserted identity is exact.
    p=1009;im=469;uv=2
    def sample(c):
        def base(b):
            f=lambda q:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(uv,int(m[0]),p)for m,a in q.to_dict().items())%p
            d=f(b.den);assert d;return(f(b.real)+im*f(b.imag))*pow(d,-1,p)%p
        return [base(x)for x in c.values]
    def unit(c):
        M=list(map(list,zip(*[sample(c*b)for b in E.basis])))
        from flint import nmod_mat
        return int(nmod_mat(M,p).det())
    M=mu(up);assert all(not total(a*b for a,b in zip(row,up))for row in M);order=list(range(6));order=order[chart%6:]+order[:chart%6];ix=None
    for rr in itertools.combinations(order,3):
        d=det([[M[i][j]for j in[0,2,3]]for i in rr],E)
        if unit(d):ix=list(rr);break
    assert ix;A=[[M[i][j]for j in[0,2,3]]for i in ix];d=det(A,E);ann=[]
    for free in range(6):
        if free in ix:continue
        row=[zero]*6;row[free]=d
        for j,index in enumerate(ix):AA=[r[:]for r in A];AA[j]=[M[free][k]for k in[0,2,3]];row[index]=-det(AA,E)
        ann.append(row)
    vv=prim([c for row in ann for c in row]);ann=[vv[6*j:6*j+6]for j in range(3)];assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));print('L0_REMAINING_NIL_ANN',time.monotonic()-start,B.max_degrees,flush=True);stage()
    canon=[[total(z[k]*total(R[k][4*b+c]*eu[c]for c in range(4))for k in range(6))/P for b in range(4)]for z in ann];assert all(not total(x*y for x,y in zip(row,up))for row in canon);chosen=None
    order3=list(range(3));order3=order3[chart%3:]+order3[:chart%3]
    for i,j in itertools.combinations(order3,2):
        vals=[canon[i][2]*canon[j][3]-canon[i][3]*canon[j][2],zero,-canon[i][0]*canon[j][3]+canon[i][3]*canon[j][0],-canon[i][2]*canon[j][0]+canon[i][0]*canon[j][2]]
        if any(unit(c)for c in vals):chosen=i,j,vals;break
    assert chosen;i,j,a=chosen;a=prim(a);assert all(not total(x*y for x,y in zip(row,a))for row in canon);assert unit(a[0]);print('L0_REMAINING_SECOND_PLANE',time.monotonic()-start,B.max_degrees,flush=True)
    for tag,y in[('opposite_nil',um),('opposite_canonical',em)]:
        stage();K=[[total(z[k]*total(R[k][4*b+c]*y[b]for b in range(4))for k in range(6))/P for c in range(4)]for z in ann];assert all(not total(x*y for x,y in zip(row,a))for row in K)
    stage();part=[[[total(up[i]*W[4*i+j][4*b+c]for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];K=[[total(part[j][b][c]*eu[c]for c in range(4))for j in range(4)]for b in range(4)];chosen=None;order4=list(range(4));order4=order4[chart%4:]+order4[:chart%4]
    for i,j in itertools.combinations(order4,2):
        vals=[K[i][2]*K[j][3]-K[i][3]*K[j][2],zero,K[i][3]*K[j][0]-K[i][0]*K[j][3],K[i][0]*K[j][2]-K[i][2]*K[j][0]]
        if any(unit(c)for c in vals):chosen=i,j,vals;break
    assert chosen;i,j,x=chosen;x=prim(x);assert all(not total(c*d for c,d in zip(row,x))for row in K);L=[[total(part[j][b][c]*x[j]for j in range(4))for c in range(4)]for b in range(4)]
    assert all(not total(L[b][c]*a[c]for c in range(4))for b in range(4)for a in[up,eu]);assert all(not total(a[b]*L[b][c]for b in range(4))for c in range(4)for a in[um,em]);pair=[[total(y[b]*L[b][c]*a[c]for b in range(4)for c in range(4))for a in[um,em]]for y in[up,eu]];assert unit(det(pair,E));print('L0_REMAINING_FIRST_PAIRING',time.monotonic()-start,B.max_degrees,flush=True)
    enc=lambda c:[encode(x)for x in c.values]
    r={'status':'EXACT_L_ZERO_REMAINING_CUBIC_FOUR_PLANE_INCLUSIONS_AND_ONE_PAIRING','chart':chart,'sign':sign,'nil_rows':ix,'ann':[[enc(c)for c in row]for row in ann],'a':[enc(c)for c in a],'canonical_quotient':[[enc(c)for c in row]for row in canon],'functional':[enc(c)for c in x],'L':[[enc(c)for c in row]for row in L],'pairing':[[enc(c)for c in row]for row in pair],'source':source,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'algebra_products':E.products}
    (ROOT/f'work/first_I_diagonal_L_zero_remaining_chart{chart}_sign{sign}_Koszul.json').write_text(json.dumps(r,indent=2)+'\n');signal.alarm(0);return B,E,u,h,t,T,n,R,W,P,up,um,eu,em,a,ann,canon,L,pair,unit,r


if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 0,int(sys.argv[2])if len(sys.argv)>2 else 1)
