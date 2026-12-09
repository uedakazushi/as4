"""Actual four plane inclusions/pairing on residual H0 cubic; discovery only."""
import itertools,json,signal,time
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Element as BaseElement
from first_I_diagonal_L_zero_remaining_cubic_tensor import Element,det
from first_I_diagonal_H_zero_remaining_cubic_tensor import construct
from first_I_reflected_regular_points import ROOT
from first_I_primitive_tower_rows import primitive,encode
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField


def run(chart=0,sign=1,model=0):
    start=time.monotonic();B,E,s,R,W,Y,source=construct(model,chart);stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();zero,one=E.zero,E.one;total=lambda xs:sum(xs,zero);den=s*s+3*s+4
    up=[zero,one,zero,zero];um=[zero,one,zero,E((s-1)*den/(2*(s+1)**2))];eu=[one,zero,E((s-1)/(s+1)),E((s-1)/(s+1))];em=[one,zero,E(-2*(s-1)/(s+1)**2),E(s*(s-1)*(s+3)/(2*(s+1)**2))]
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
        v=[0]*5
        for i,x in enumerate(a):
            for j,y in enumerate(b):v[i+j]=(v[i+j]+x*y)%p
        for k in [4,3]:
            for j in range(3):v[k-3+j]=(v[k-3+j]-v[k]*qfinite[j])%p
        return v[:3]
    def unit(c):
        v=sample(c);return int(nmod_mat(list(map(list,zip(*[finite_mul(v,[int(i==j)for i in range(3)])for j in range(3)]))),p).det())
    normalization=[]
    def projective(xs):
        # A projective scalar formula uses the already retained scalar domain;
        # every returned actual coordinate is rechecked in the degree100 field.
        K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den))
        G=__import__('first_I_diagonal_L_zero_remaining_cubic_tensor',fromlist=['Algebra']).Algebra(K,[lift(c)for c in E.q]);vs=[Element(G,[lift(c)for c in x.values])for x in xs];cc=next(c for c in range(chart+2,chart+10)if unit(xs[0]+c*xs[2]+c*c*xs[3]));theta=vs[0]+cc*vs[2]+cc*cc*vs[3];inv=G.inverse(theta);out=[x*inv for x in vs];assert all(vs[j]==out[j]*theta for j in range(4))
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
    vv=prim([c for row in ann for c in row]);ann=[vv[6*j:6*j+6]for j in range(3)];assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));print('H0_REMAINING_NIL_ANN','degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True);stage()
    canon=[[total(z[k]*total(R[k][4*b+c]*eu[c]for c in range(4))for k in range(6))for b in range(4)]for z in ann];flat=prim([c for row in canon for c in row]);canon=[flat[4*j:4*j+4]for j in range(3)];assert all(not total(x*y for x,y in zip(row,up))for row in canon);chosen=None;order3=list(range(3));order3=order3[chart%3:]+order3[:chart%3]
    for i,j in itertools.combinations(order3,2):
        vals=[canon[i][2]*canon[j][3]-canon[i][3]*canon[j][2],zero,-canon[i][0]*canon[j][3]+canon[i][3]*canon[j][0],-canon[i][2]*canon[j][0]+canon[i][0]*canon[j][2]]
        # Gauge a1=0 works because up1=1, independent of its other coordinates.
        if any(unit(c)for c in vals):chosen=i,j,vals;break
    assert chosen;i,j,a=chosen;a=projective(prim(a));assert all(not total(x*y for x,y in zip(row,a))for row in canon);assert unit(a[0]);print('H0_REMAINING_SECOND_PLANE','degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True)
    for tag,y in[('opposite_nil',um),('opposite_canonical',em)]:
        stage();K=[[total(z[k]*total(R[k][4*b+c]*y[b]for b in range(4))for k in range(6))for c in range(4)]for z in ann];assert all(not total(x*y for x,y in zip(row,a))for row in K)
    stage();part=[[[total(up[i]*W[4*i+j][4*b+c]for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];K=[[total(part[j][b][c]*eu[c]for c in range(4))for j in range(4)]for b in range(4)];chosen=None;order4=list(range(4));order4=order4[chart%4:]+order4[:chart%4]
    for i,j in itertools.combinations(order4,2):
        vals=[K[i][2]*K[j][3]-K[i][3]*K[j][2],zero,K[i][3]*K[j][0]-K[i][0]*K[j][3],K[i][0]*K[j][2]-K[i][2]*K[j][0]]
        if any(unit(c)for c in vals):chosen=i,j,vals;break
    assert chosen;i,j,x=chosen;x=projective(prim(x));assert all(not total(c*d for c,d in zip(row,x))for row in K);L=[[total(part[j][b][c]*x[j]for j in range(4))for c in range(4)]for b in range(4)];assert all(not total(L[b][c]*a[c]for c in range(4))for b in range(4)for a in[up,eu]);assert all(not total(a[b]*L[b][c]for b in range(4))for c in range(4)for a in[um,em]);pair=[[total(y[b]*L[b][c]*a[c]for b in range(4)for c in range(4))for a in[um,em]]for y in[up,eu]];assert unit(det(pair,E));print('H0_REMAINING_FIRST_PAIRING','degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True)
    enc=lambda c:[encode(x)for x in c.values];r={'status':'EXACT_H_ZERO_REMAINING_CUBIC_FOUR_PLANE_INCLUSIONS_AND_ONE_PAIRING','chart':chart,'sign':sign,'model':model,'nil_rows':ix,'ann':[[enc(c)for c in row]for row in ann],'a':[enc(c)for c in a],'canonical':[[enc(c)for c in row]for row in canon],'functional':[enc(c)for c in x],'projective_scalar_normalizations':normalization,'L':[[enc(c)for c in row]for row in L],'pairing':[[enc(c)for c in row]for row in pair],'source':source,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'algebra_products':E.products};(ROOT/f'work/first_I_diagonal_H_zero_remaining_model{model}_chart{chart}_sign{sign}_Koszul.json').write_text(json.dumps(r,indent=2)+'\n');signal.alarm(0);return B,E,s,R,W,up,um,eu,em,a,ann,canon,L,pair,unit,r


if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 0,int(sys.argv[2])if len(sys.argv)>2 else 1,int(sys.argv[3])if len(sys.argv)>3 else 0)
