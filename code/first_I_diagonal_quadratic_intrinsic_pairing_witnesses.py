"""Intrinsic Frobenius functional omega(v*x*(-)) from a small original kernel.

A two-row cofactor selects x with w(v,x,-,e)=0. This replaces the much
larger quotient-annihilator cofactor.600s/2GiB,120s stages,field100/40000bit
and1m products;no trace/finite-period assumption is needed by the pencil lemma.
"""
import itertools,json,signal,time
from first_I_diagonal_quadratic_direct_kernel_witnesses import run as kernels
from first_I_diagonal_quadratic_mixed_basis import Element
from first_I_primitive_tower_rows import primitive,encode
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,Q,h,t,S,U,n,ii,R,W,P,up,um,eu,em,a,amin,ann,annmin,canonical,ff,source,previous=kernels();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();zero,one=Q.zero,Q.one;total=lambda xs:sum(xs,zero);lift=lambda c:NativeQuadraticFraction(Q,E(c),E.zero)
    def enc(c):return[[encode(x)for x in c.a.values],[encode(x)for x in c.b.values]]
    def prim(v):
        old=[x for c in v for x in c.a.values+c.b.values];p,scalar=primitive(dict(enumerate(old)),B);it=iter([p[i]for i in range(len(old))]);return[NativeQuadraticFraction(Q,Element(E,[next(it)for _ in range(4)]),Element(E,[next(it)for _ in range(4)]))for c in v]
    partial=[[[total(up[i]*lift(W[4*i+j][4*b+c])for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];K=[[total(partial[j][b][c]*eu[c]for c in range(4))for j in range(4)]for b in range(4)];chosen=None
    for i,j in itertools.combinations(range(4),2):
        cs=[]
        for p,q in[(2,3),(3,0),(0,2)]:
            d=ff.add(ff.mul(ff.element(K[i][p]),ff.element(K[j][q])),ff.neg(ff.mul(ff.element(K[i][q]),ff.element(K[j][p]))));cs.append(d)
        if any(ff.norm(c)for c in cs):chosen=i,j;break
    assert chosen;i,j=chosen;x=[K[i][2]*K[j][3]-K[i][3]*K[j][2],zero,K[i][3]*K[j][0]-K[i][0]*K[j][3],K[i][0]*K[j][2]-K[i][2]*K[j][0]];x=prim(x);assert all(not total(c*d for c,d in zip(row,x))for row in K);print('INTRINSIC_FROBENIUS_FUNCTIONAL_KERNEL_EXACT','rows',[i,j],'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);stage();L=[[total(partial[j][b][c]*x[j]for j in range(4))for c in range(4)]for b in range(4)];assert all(not total(L[b][c]*v[c]for c in range(4))for b in range(4)for v in[up,eu]);assert all(not total(v[b]*L[b][c]for b in range(4))for c in range(4)for v in[um,em]);A=[[total(v[b]*L[b][c]*z[c]for b in range(4)for c in range(4))for z in[um,em]]for v in[up,eu]];D=[[c.conjugate()for c in row]for row in A];Lmin=[[c.conjugate()for c in row]for row in L];print('INTRINSIC_TWO_PAIRINGS_KERNELS_EXACT','seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    report={'status':'EXACT_REMAINING_DIAGONAL_INTRINSIC_TWO_PAIRING_KERNELS_NO_RANK_OR_AS_ADOPTION_YET','original_four_plane_kernel_cycle':previous,'Frobenius_functional_definition':'Lplus(a,b)=w(vplus,x,a,b);Lminus=xi-conjugateLplus','small_original_kernel_minor_rows':[i,j],'x':[enc(c)for c in x],'Lplus':[[enc(c)for c in row]for row in L],'Aplus':[[enc(c)for c in row]for row in A],'Aminus':[[enc(c)for c in row]for row in D],'all_actual_right_parent_and_left_opposite_parent_kernels_exact':True,'no_finite_hyperplane_period_assumed':True,'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_quadratic_intrinsic_pairing_witnesses_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,E,Q,h,t,S,U,n,ii,R,W,P,up,um,eu,em,a,amin,ann,annmin,canonical,ff,source,L,A,D,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_intrinsic_pairing_witnesses_STOP.json').write_text(json.dumps({'status':'INTRINSIC_PAIRING_WITNESSES_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
