"""New two-parameter h1 point-plane probe,primitive cofactors before division.

600s/2GiB whole,120s per stage,both n/t degree100,40000bits,1mproducts.
No closed Koszul conclusion is inferred from a finite pivot guide.
"""
import functools,itertools,json,resource,signal,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h1_tower_tensor import construct
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction


def run():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,F,E,n,t,ii,v,C,W,R=construct();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));Q=NativeQuadraticFunctionField(E,t*t-4);lift=lambda a:NativeQuadraticFraction(Q,E(a),E.zero);R=[[lift(c)for c in row]for row in R];zero,one=Q.zero,Q.one;up=[zero,one,(-lift(t)+Q.generator)/2,zero];um=[zero,one,(-lift(t)-Q.generator)/2,zero];p=1009;point={'p':p,'n':2,'t':3,'i':469,'k':578,'eta':72,'xi':244}
    def evpoly(poly):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,c in poly.to_dict().items())%p
    def evB(c):return(evpoly(c.real)+point['i']*evpoly(c.imag))%p*pow(evpoly(c.den),-1,p)%p
    def evF(c):return(evB(c.a)+point['k']*evB(c.b))%p
    def evE(c):return(evF(c.a)+point['eta']*evF(c.b))%p
    def sample(c):return(evE(c.a)+point['xi']*evE(c.b))%p
    assert point['k']**2%p==evB(F.square)and point['eta']**2%p==evF(E.square)and point['xi']**2%p==evE(Q.square)
    def determinant(M):
        out=zero
        for pm in itertools.permutations(range(len(M))):
            value=one
            for i,j in enumerate(pm):value*=M[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(M))for j in range(i+1,len(M)))%2 else 1)*value
        return out
    @functools.cache
    def pf(ids):
        if not ids:return E.one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),E.zero)
    P=lift(pf(tuple(range(6))));mu=[[R[i][4*a+1]+up[2]*R[i][4*a+2]for a in range(4)]for i in range(6)];assert all(not sum((a*b for a,b in zip(row,up)),zero)for row in mu);mm=nmod_mat([[sample(c)for c in row]for row in mu],p);rr,rank=mm.transpose().rref();assert rank==3;rows=[next(j for j in range(6)if rr[i,j])for i in range(3)];cols=[0,2,3];A=[[mu[i][j]for j in cols]for i in rows];dd=determinant(A);assert sample(dd);ann=[]
    for free in range(6):
        if free in rows:continue
        row=[zero]*6;row[free]=dd
        for j,index in enumerate(rows):M=[a[:]for a in A];M[j]=[mu[free][k]for k in cols];row[index]=-determinant(M)
        assert all(not sum((row[i]*mu[i][j]for i in range(6)),zero)for j in range(4));ann.append(row)
    print('EXACT_DIAGONAL_H1_PRIMITIVE_NIL_ANNIHILATOR','seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True);constraints=[[sum((z[k]*sum((R[k][4*i+a]*um[i]for i in range(4)),zero)for k in range(6)),zero)for a in range(4)]for z in ann];assert all(not row[1]and not row[2]for row in constraints);chosen=next(row for row in constraints if sample(row[3]));ca,cd=chosen[0]/P,chosen[3]/P;rho=-ca/cd;assert all(not(row[0]+rho*row[3])for row in constraints);print('EXACT_DIAGONAL_H1_POINT_PLANE','seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True)
    leaves=lambda c:([c]if hasattr(c,'raw')else leaves(c.a)+leaves(c.b));shape=[bool(a)for a in leaves(rho)];actual=[max(int(poly.degrees()[j])for c in leaves(rho)for poly in[c.real,c.imag,c.den])for j in range(2)];report={'status':'EXACT_DIAGONAL_H1_POINT_PLANE_ONLY_NO_KOSZUL_COMPLETION','seconds':time.monotonic()-start,'finite_pivot_guide':point,'primitive_annihilator_selected_rows':rows,'sample_rank3_determinant':sample(dd),'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'rho_nonzero_basis_pattern':shape,'actual_rho_max_degrees':actual};(ROOT/'work/first_I_diagonal_h1_point_plane_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,F,E,Q,up,um,R,W,rho,sample,point,report,P


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_h1_point_plane_STOP.json').write_text(json.dumps({'status':'BOUNDED_DIAGONAL_H1_POINT_PLANE_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
