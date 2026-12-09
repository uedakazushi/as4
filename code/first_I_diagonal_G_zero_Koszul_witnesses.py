"""Actual four plane inclusions/pairing on residual G0 quartic; discovery only."""
import itertools,json,signal,time
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Element as BaseElement
from first_I_diagonal_L_zero_remaining_cubic_tensor import Element,det
from first_I_diagonal_G_zero_quartic_tensor import construct
from first_I_reflected_regular_points import ROOT
from first_I_primitive_tower_rows import primitive,encode
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField


def run(chart=0,sign=1,model=0):
    start=time.monotonic();B,E,s,R,W,Y,source=construct(model,chart);stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();zero,one=E.zero,E.one;total=lambda xs:sum(xs,zero);den=s*s-6*s+1
    up=[zero,one,zero,zero];um=[zero,one,zero,E(den/4)];eu=[one,zero,E((s+1)/2),E((s+1)/2)];em=[one,zero,E(-(s*s-4*s-1)/2),E(-(s-3)*(s+1)/4)]
    if sign==-1:up,um,eu,em=um,up,em,eu
    def mu(x):return[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)]
    def prim(xs):
        flat={E.d*i+j:c for i,x in enumerate(xs)for j,c in enumerate(x.values)};out,scale=primitive(flat,B);return[Element(E,[out[E.d*i+j]for j in range(E.d)])for i in range(len(xs))]
    p=1009;im=469;sv=4
    def sample(c):
        def base(b):
            f=lambda q:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(sv,int(m[0]),p)for m,a in q.to_dict().items())%p
            d=f(b.den);assert d;return(f(b.real)+im*f(b.imag))*pow(d,-1,p)%p
        return[base(x)for x in c.values]
    qfinite=[sample(E(c))[0]for c in E.q]
    def finite_mul(a,b):
        v=[0]*(2*E.d-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):v[i+j]=(v[i+j]+x*y)%p
        for k in range(2*E.d-2,E.d-1,-1):
            for j in range(E.d):v[k-E.d+j]=(v[k-E.d+j]-v[k]*qfinite[j])%p
        return v[:E.d]
    def unit(c):
        v=sample(c);return int(nmod_mat(list(map(list,zip(*[finite_mul(v,[int(i==j)for i in range(E.d)])for j in range(E.d)]))),p).det())
    normalization=[];ann_normalization=[];scalar_zero_checks=[]
    def scalar_zero(identities):
        # These products prove scalar zero identities; no intermediate is
        # returned as a tensor, plane, relation, or pairing coordinate.
        K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=__import__('first_I_diagonal_L_zero_remaining_cubic_tensor',fromlist=['Algebra']).Algebra(K,[lift(c)for c in E.q]);convert=lambda c:Element(G,[lift(a)for a in c.values]);count=0
        for terms in identities:
            value=G.zero
            for factors in terms:
                term=G.one
                for c in factors:term*=convert(c)
                value+=term
            assert not value;count+=1
        scalar_zero_checks.append({'scalar_identity_count':count,'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications})
    def scalar_divide(xs,denominator):
        K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=__import__('first_I_diagonal_L_zero_remaining_cubic_tensor',fromlist=['Algebra']).Algebra(K,[lift(c)for c in E.q]);vs=[Element(G,[lift(c)for c in x.values])for x in xs];den=Element(G,[lift(c)for c in denominator.values]);inv=G.inverse(den);out=[x*inv for x in vs];assert all(a==b*den for a,b in zip(vs,out))
        def leaf(c):return B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))
        ann_normalization.append({'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications});return[Element(E,[leaf(c)for c in x.values])for x in out]
    def projective(xs):
        # A projective scalar formula uses the already retained scalar domain;
        # every returned actual coordinate is rechecked in the degree100 field.
        K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den))
        G=__import__('first_I_diagonal_L_zero_remaining_cubic_tensor',fromlist=['Algebra']).Algebra(K,[lift(c)for c in E.q]);vs=[Element(G,[lift(c)for c in x.values])for x in xs];cc=next(c for c in range(chart+2,chart+10)if unit(xs[0]+c*xs[2]+c*c*xs[3]));theta=vs[0]+cc*vs[2]+cc*cc*vs[3];inv=G.inverse(theta);out=[x*inv for x in vs];assert all(vs[j]==out[j]*theta for j in range(4))
        def leaf(c):return B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))
        normalization.append({'functional':[1,0,cc,cc*cc],'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications});return[Element(E,[leaf(c)for c in x.values])for x in out]
    def cross_has_unit(x,y):
        x=list(map(sample,x));y=list(map(sample,y));sub=lambda a,b:[(c-d)%p for c,d in zip(a,b)];vals=[sub(finite_mul(x[2],y[3]),finite_mul(x[3],y[2])),[0]*E.d,sub(finite_mul(x[3],y[0]),finite_mul(x[0],y[3])),sub(finite_mul(x[0],y[2]),finite_mul(x[2],y[0]))]
        return any(int(nmod_mat(list(map(list,zip(*[finite_mul(v,[int(i==j)for i in range(E.d)])for j in range(E.d)]))),p).det())for v in vals)
    def projective_cross(x,y):
        # Compute the projective 2x2 Cramer formula before returning any
        # coordinates to the accepted100degree domain. The arbitrary
        # unnormalized cross-product gauge is not a tensor coordinate.
        K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=__import__('first_I_diagonal_L_zero_remaining_cubic_tensor',fromlist=['Algebra']).Algebra(K,[lift(c)for c in E.q]);convert=lambda c:Element(G,[lift(a)for a in c.values]);x=list(map(convert,x));y=list(map(convert,y));vs=[x[2]*y[3]-x[3]*y[2],G.zero,x[3]*y[0]-x[0]*y[3],x[0]*y[2]-x[2]*y[0]];cc=next(c for c in range(chart+2,chart+10)if unit(vs[0]+c*vs[2]+c*c*vs[3]));theta=vs[0]+cc*vs[2]+cc*cc*vs[3];inv=G.inverse(theta);out=[c*inv for c in vs];assert all(a==b*theta for a,b in zip(vs,out))
        def leaf(c):return B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))
        normalization.append({'functional':[1,0,cc,cc*cc],'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications});return[Element(E,[leaf(c)for c in x.values])for x in out]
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
    vv=prim([c for row in ann for c in row]);ann=[vv[6*j:6*j+6]for j in range(3)];free=next(j for j in range(6)if j not in ix);vv=scalar_divide([c for row in ann for c in row],ann[0][free]);ann=[vv[6*j:6*j+6]for j in range(3)];assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));print('G0_REMAINING_NIL_ANN','degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True);stage()
    canon=[[total(z[k]*total(R[k][4*b+c]*eu[c]for c in range(4))for k in range(6))for b in range(4)]for z in ann];flat=prim([c for row in canon for c in row]);divisor=next(c for c in flat if unit(c));flat=scalar_divide(flat,divisor);canon=[flat[4*j:4*j+4]for j in range(3)];assert all(not total(x*y for x,y in zip(row,up))for row in canon);chosen=None;order3=list(range(3));order3=order3[chart%3:]+order3[:chart%3]
    for i,j in itertools.combinations(order3,2):
        if cross_has_unit(canon[i],canon[j]):chosen=i,j;break
    assert chosen;i,j=chosen;a=projective_cross(canon[i],canon[j]);scalar_zero([[(x,y)for x,y in zip(row,a)]for row in canon]);assert unit(a[0]);print('G0_REMAINING_SECOND_PLANE','degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True)
    for tag,y in[('opposite_nil',um),('opposite_canonical',em)]:
        stage();scalar_zero([[(z[k],R[k][4*b+c],y[b],a[c])for k in range(6)for b in range(4)for c in range(4)]for z in ann])
    stage();part=[[[total(up[i]*W[4*i+j][4*b+c]for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];K=[[total(part[j][b][c]*eu[c]for c in range(4))for j in range(4)]for b in range(4)];chosen=None;order4=list(range(4));order4=order4[chart%4:]+order4[:chart%4]
    for i,j in itertools.combinations(order4,2):
        if cross_has_unit(K[i],K[j]):chosen=i,j;break
    assert chosen;i,j=chosen;x=projective_cross(K[i],K[j]);scalar_zero([[(c,d)for c,d in zip(row,x)]for row in K]);L=[[total(part[j][b][c]*x[j]for j in range(4))for c in range(4)]for b in range(4)];assert all(not total(L[b][c]*a[c]for c in range(4))for b in range(4)for a in[up,eu]);assert all(not total(a[b]*L[b][c]for b in range(4))for c in range(4)for a in[um,em]);pair=[[total(y[b]*L[b][c]*a[c]for b in range(4)for c in range(4))for a in[um,em]]for y in[up,eu]];fv=[[sample(c)for c in row]for row in pair];detf=[(a-b)%p for a,b in zip(finite_mul(fv[0][0],fv[1][1]),finite_mul(fv[0][1],fv[1][0]))];assert int(nmod_mat(list(map(list,zip(*[finite_mul(detf,[int(i==j)for i in range(E.d)])for j in range(E.d)]))),p).det());print('G0_REMAINING_FIRST_PAIRING','degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True)
    enc=lambda c:[encode(x)for x in c.values];r={'status':'EXACT_H_ZERO_REMAINING_QUARTIC_FOUR_PLANE_INCLUSIONS_AND_ONE_PAIRING','chart':chart,'sign':sign,'model':model,'nil_rows':ix,'ann':[[enc(c)for c in row]for row in ann],'a':[enc(c)for c in a],'canonical':[[enc(c)for c in row]for row in canon],'functional':[enc(c)for c in x],'projective_scalar_normalizations':normalization,'common_ann_and_canonical_scalar_normalizations':ann_normalization,'scalar_zero_identity_verifications':scalar_zero_checks,'L':[[enc(c)for c in row]for row in L],'pairing':[[enc(c)for c in row]for row in pair],'source':source,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'algebra_products':E.products};(ROOT/f'work/first_I_diagonal_G_zero_remaining_model{model}_chart{chart}_sign{sign}_Koszul.json').write_text(json.dumps(r,indent=2)+'\n');signal.alarm(0);return B,E,s,R,W,up,um,eu,em,a,ann,canon,L,pair,unit,r


if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 0,int(sys.argv[2])if len(sys.argv)>2 else 1,int(sys.argv[3])if len(sys.argv)>3 else 0)
