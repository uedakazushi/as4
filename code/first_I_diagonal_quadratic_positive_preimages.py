"""Different direct method: cancel the known P before plane cofactors.

Use mixed basis and original linear relations;derive the minus side by
xi-conjugation.600s/2GiB,120s each stage,fielddegree100/40000bits unchanged.
Scalar Cramer retains its separate1600/250000bit/1m-product budget.
"""
import itertools,json,signal,time
from first_I_diagonal_quadratic_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Element
from first_I_mixed_quartic_finite_norm import Finite
from first_I_quartic_scalar_Cramer_division import prepare
from first_I_primitive_tower_rows import primitive,encode
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,h,t,S,U,n,ii,v,C,W,R,P,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();Q=NativeQuadraticFunctionField(E,E(t*t-4));lift=lambda c:NativeQuadraticFraction(Q,E(c),E.zero);R=[[lift(c)for c in row]for row in R];zero,one=Q.zero,Q.one;H,T,N=lift(E(h)),lift(E(t)),lift(n);xi=Q.generator;up=[zero,one,(-T+xi)/2,zero];um=[c.conjugate()for c in up];eu=[one,zero,H-N,(T+xi)/(2*H)];em=[c.conjugate()for c in eu];total=lambda a:sum(a,zero)
    def det(A):
        out=zero
        for pm in itertools.permutations(range(len(A))):
            term=one
            for i,j in enumerate(pm):term*=A[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else 1)*term
        return out
    def enc(c):return[[encode(x)for x in c.a.values],[encode(x)for x in c.b.values]]
    def prim(v):
        a=[x for c in v for x in c.a.values+c.b.values];p,scalar=primitive(dict(enumerate(a)),B);it=iter([p[j]for j in range(len(a))]);return[NativeQuadraticFraction(Q,Element(E,[next(it)for _ in range(4)]),Element(E,[next(it)for _ in range(4)]))for c in v],scalar
    def mu(x):return[[total(R[k][4*a+b]*x[b]for b in range(4))for a in range(4)]for k in range(6)]
    M=mu(up);ff=None;ix=None
    for hv,tv in[(2,3),(3,3),(4,3),(5,3),(469,3),(2,5),(3,5),(4,5)]:
        try:
            f=Finite(E,hv,tv,1009,469);mm=[[f.element(c)for c in row]for row in M];rows=next((r for r in itertools.combinations(range(6),3)if f.norm(f.det([[mm[i][j]for j in[0,2,3]]for i in r]))),None)
            if rows is not None:ff,ix=f,rows;break
        except AssertionError:continue
    assert ff and ix;A=[[M[i][j]for j in[0,2,3]]for i in ix];dd=det(A);ann=[]
    for free in range(6):
        if free in ix:continue
        row=[zero]*6;row[free]=dd
        for j,index in enumerate(ix):AA=[r[:]for r in A];AA[j]=[M[free][k]for k in[0,2,3]];row[index]=-det(AA)
        ann.append(row)
    raw,annscalar=prim([c for row in ann for c in row]);ann=[raw[6*i:6*i+6]for i in range(3)];assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));print('PCANCELED_NIL_ANN_READY','seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);stage();solve,pnorm,info=prepare(E,P)
    def divide(c):return NativeQuadraticFraction(Q,Element(E,solve(c.a).values),Element(E,solve(c.b).values))
    def colmatrix(x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    rawmat=colmatrix(eu);mat=[[divide(c)for c in row]for row in rawmat];assert all(not total(a*b for a,b in zip(row,up))for row in mat);print('EXACT_PCANCELED_CANONICAL_QUOTIENT','seconds',time.monotonic()-start,'degrees',B.max_degrees,'scalar',info()['scalar_max_degrees'],flush=True);stage();chosen=None
    for i,j in itertools.combinations(range(3),2):
        df=ff.add(ff.mul(ff.element(mat[i][2]),ff.element(mat[j][3])),ff.neg(ff.mul(ff.element(mat[i][3]),ff.element(mat[j][2]))))
        if ff.norm(df):chosen=i,j;break
    assert chosen;i,j=chosen;d=mat[i][2]*mat[j][3]-mat[i][3]*mat[j][2];a=[d,zero,-mat[i][0]*mat[j][3]+mat[i][3]*mat[j][0],-mat[i][2]*mat[j][0]+mat[i][0]*mat[j][2]];a,scalar=prim(a);assert all(not total(x*y for x,y in zip(row,a))for row in mat);amin=[c.conjugate()for c in a];annmin=[[c.conjugate()for c in row]for row in ann];print('EXACT_PCANCELED_SECOND_PLANE','seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);stage();prefix={'status':'EXACT_P_CANCELED_SECOND_PLANE_PREFIX_NOT_YET_FOUR_CYCLE','a':[enc(c)for c in a],'ann':[[enc(c)for c in row]for row in ann],'canonical_quotient':[[enc(c)for c in row]for row in mat]};(ROOT/'work/first_I_diagonal_quadratic_positive_preimage_prefix.json').write_text(json.dumps(prefix,indent=2)+'\n');g=divide(dd);assert not any(g.a.values[1:])and not any(g.b.values[1:]),'nil3minor divided by P descends to the quadratic nil base';adjA=[]
    for r in range(3):
        adjrow=[]
        for c in range(3):adjrow.append(((-1)**(r+c))*det([[A[i][j]for j in range(3)if j!=r]for i in range(3)if i!=c]))
        adjA.append(adjrow)
    invA=[[divide(c)/g for c in row]for row in adjA];assert all(total(A[i][k]*invA[k][j]for k in range(3))==Q(int(i==j))for i in range(3)for j in range(3));print('EXACT_POSITIVE_NIL_PREIMAGE_INVERSE_READY','seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);preimages=[]
    for tag,y in[('opposite_nil',um),('opposite_canonical',em)]:
        stage();r=[total(R[k][4*b+c]*y[b]*a[c]for b in range(4)for c in range(4))for k in range(6)];sol=[total(invA[j][k]*r[ix[k]]for k in range(3))for j in range(3)];assert all(total(M[k][col]*val for col,val in zip([0,2,3],sol))==r[k]for k in range(6));preimages.append({'target':tag,'coefficients':[enc(c)for c in sol]});print('EXACT_SECONDARY_COLON_POSITIVE_PREIMAGE',tag,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    second=[];print('EXACT_POSITIVE_PREIMAGE_FOUR_PLANE_CYCLE','seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    report={'status':'EXACT_REMAINING_BRANCH_P_CANCELED_FOUR_PLANE_COLON_CYCLE_NO_AS_CLAIM_YET','canonical_formula':'epm=(1,0,h-n,(t+/-xi)/(2h));n=h+1+h^-1','nil_minor_rows':list(ix),'second_colon_minor_rows':[i,j],'a':[enc(c)for c in a],'ann':[ [enc(c)for c in row]for row in ann],'canonical_quotient_after_exact_P_division':[[enc(c)for c in row]for row in mat],'secondary_colon_positive_preimages':preimages,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'scalar_Cramer':info(),'finite_base':{'p':ff.p,'h':ff.h,'t':ff.t,'i':ff.imag}};(ROOT/'work/first_I_diagonal_quadratic_positive_preimages_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,E,Q,h,t,S,U,n,ii,R,W,P,up,um,eu,em,a,amin,ann,annmin,mat,second,divide,ff,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_positive_preimages_STOP.json').write_text(json.dumps({'status':'PCANCELED_NIL_PLANES_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
