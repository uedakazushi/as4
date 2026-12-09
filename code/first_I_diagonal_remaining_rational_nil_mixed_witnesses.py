"""Fresh original four-plane identities in the rational-nil mixed quartic.

No all-closed AS claim. Old positive candidates are freshly checked after
t=u+1/u,xi=u-1/u. Returned coordinates100/40000bits; scalar identities and
projective minors1600/250000bits,120s stages/600s/2GiB.
"""
import itertools,json,signal,time
import sympy as sp
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_mixed_quartic_finite_norm import Finite
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run(chart=0):
    start=time.monotonic();B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda c:Element(G,[lift(x)for x in c.values]);RR=[[cv(c)for c in row]for row in R];WW=[[cv(c)for c in row]for row in W];vplus,vminus,eplus,eminus,aa=[[cv(c)for c in row]for row in[up,um,ep,em,a]];nn=[[cv(c)for c in row]for row in ann];zero,one=G.zero,G.one;total=lambda xs:sum(xs,zero)
    def right(x):return[[total(RR[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)]
    def left(x):return[[total(RR[k][4*b+c]*x[b]for b in range(4))for c in range(4)]for k in range(6)]
    M=right(vplus);assert all(not total(z[k]*M[k][j]for k in range(6))for z in nn for j in range(4));print('RATIONAL_NIL_MIXED_ALL_ORIGINAL_NIL_KERNELS_EXACT','scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);stage();ME=right(eplus);canonical=[[total(z[k]*ME[k][b]for k in range(6))for b in range(4)]for z in nn];assert all(not total(c*d for c,d in zip(row,aa))for row in canonical);assert all(not total(c*d for c,d in zip(row,vplus))for row in canonical)
    for name,y in[('minus_nil',vminus),('minus_parent',eminus)]:
        stage();MM=left(y);rows=[[total(z[k]*MM[k][c]for k in range(6))for c in range(4)]for z in nn];assert all(not total(c*d for c,d in zip(row,aa))for row in rows);print('RATIONAL_NIL_MIXED_ORIGINAL_SECONDARY_KERNEL',name,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True)
    stage();part=[[[total(vplus[i]*WW[4*i+j][4*b+c]for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];KK=[[total(part[j][b][c]*eplus[c]for c in range(4))for j in range(4)]for b in range(4)];p=1009;xi=int(sp.sqrt_mod(5,p,all_roots=True)[0]);uv=(3+xi)*pow(2,-1,p)%p;ffs=[Finite(G,2,uv,p,469),Finite(G,2,pow(uv,-1,p),p,469)]
    def value(ff,c):return tuple(ff.base(x)for x in c.values)
    def norm4(ff,c):return int(nmod_mat(list(map(list,zip(*[ff.mul4(c,tuple(int(i==j)for i in range(4)))for j in range(4)]))),p).det())
    order=list(range(4));order=order[chart%4:]+order[:chart%4];chosen=None
    for i,j in itertools.combinations(order,2):
        vals=[KK[i][2]*KK[j][3]-KK[i][3]*KK[j][2],zero,KK[i][3]*KK[j][0]-KK[i][0]*KK[j][3],KK[i][0]*KK[j][2]-KK[i][2]*KK[j][0]]
        if all(any(norm4(ff,value(ff,c))for c in vals)for ff in ffs):chosen=i,j,vals;break
    assert chosen;i,j,x=chosen;flat={4*k+l:c for k,a in enumerate(x)for l,c in enumerate(a.values)};out,scale=primitive(flat,K);x=[Element(G,[out[4*k+l]for l in range(4)])for k in range(4)];assert all(not total(c*d for c,d in zip(row,x))for row in KK);print('RATIONAL_NIL_MIXED_INTRINSIC_FUNCTIONAL_EXACT','rows',[i,j],'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);stage();L=[[total(part[j][b][c]*x[j]for j in range(4))for c in range(4)]for b in range(4)];assert all(not total(L[b][c]*y[c]for c in range(4))for b in range(4)for y in[vplus,eplus]);assert all(not total(y[b]*L[b][c]for b in range(4))for c in range(4)for y in[vminus,eminus]);pair=[[total(y[b]*L[b][c]*z[c]for b in range(4)for c in range(4))for z in[vminus,eminus]]for y in[vplus,eplus]]
    def finite_det2(ff,A):return tuple((x-y)%p for x,y in zip(ff.mul4(value(ff,A[0][0]),value(ff,A[1][1])),ff.mul4(value(ff,A[0][1]),value(ff,A[1][0]))))
    assert all(norm4(ff,finite_det2(ff,pair))for ff in ffs)
    def leaf(c):return B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))
    def returned(c):return Element(E,[leaf(x)for x in c.values])
    xx=list(map(returned,x));LL=[[returned(c)for c in row]for row in L];PP=[[returned(c)for c in row]for row in pair];enc=lambda c:[encode(x)for x in c.values]
    report={'status':'EXACT_RATIONAL_NIL_MIXED_FOUR_PLANE_KERNEL_CYCLE_AND_INTRINSIC_PAIRING_ONLY_NO_ALL_CLOSED_AS_CLAIM','chart':chart,'source':source,'all_original_nil_and_three_plane_kernel_products_exact':True,'functional_minor_rows':[i,j],'functional':[enc(c)for c in xx],'L':[[enc(c)for c in row]for row in LL],'pairing':[[enc(c)for c in row]for row in PP],'proper_finite_both_nil_witness':{'p':p,'i':469,'h':2,'u':[uv,pow(uv,-1,p)],'physical_t':3},'second_nil':'Obtained by coefficient u->u^-1,fixing h,t,table,S,U,actualalgebra.The plus identities are freshly checked here.','actual_rank_norms_and_closed_cover_pending':True,'accepted_degrees':B.max_degrees,'scalar_max_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_remaining_rational_nil_mixed_chart{chart}_witnesses.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'accepted',B.max_degrees,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,h,u,n,t,R,W,up,um,ep,em,a,ann,xx,LL,PP,report


if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 0)
