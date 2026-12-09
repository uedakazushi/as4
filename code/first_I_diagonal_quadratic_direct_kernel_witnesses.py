"""Different contraction order: verify only the two required secondary kernels.

Positive a/ann coefficient candidates are independently checked against
fresh original tensors. No secondary full quotient matrix is formed.
600s/2GiB,120s stages,field100/40000bits/1m products unchanged;
only the retained separate scalar Cramer domain uses1600/250000bits.
"""
import json,signal,time,hashlib
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Element as BaseElement
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_diagonal_quadratic_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Element
from first_I_quartic_scalar_Cramer_division import prepare
from first_I_mixed_quartic_finite_norm import Finite
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
INPUT='research_inputs/first_I_diagonal_quadratic_nil_plane_candidate_input.json.gz'


def run():
    start=time.monotonic();B,E,h,t,S,U,n,ii,v,C,W,R,P,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();Q=NativeQuadraticFunctionField(E,E(t*t-4));lift=lambda c:NativeQuadraticFraction(Q,E(c),E.zero);R=[[lift(c)for c in row]for row in R];zero,one=Q.zero,Q.one;H,T,N=lift(E(h)),lift(E(t)),lift(n);xi=Q.generator;up=[zero,one,(-T+xi)/2,zero];um=[c.conjugate()for c in up];eu=[one,zero,H-N,(T+xi)/(2*H)];em=[c.conjugate()for c in eu];total=lambda xs:sum(xs,zero)
    def base(c):
        pol=lambda data:B.context.from_dict({tuple(m):fmpq(v)for m,v in data});return BaseElement(B,GaussianMultivariateFraction(B.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
    def dec(c):return NativeQuadraticFraction(Q,Element(E,[base(x)for x in c[0]]),Element(E,[base(x)for x in c[1]]))
    def enc(c):return[[encode(x)for x in c.a.values],[encode(x)for x in c.b.values]]
    data=archive(INPUT);a=[dec(c)for c in data['a']];ann=[[dec(c)for c in row]for row in data['ann']];amin=[c.conjugate()for c in a];annmin=[[c.conjugate()for c in row]for row in ann];ff=Finite(E,2,3,1009,469)
    def mu(x):return[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)]
    M=mu(up);assert all(not total(M[k][b]*up[b]for b in range(4))for k in range(6));assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));assert ff.norm(ff.element(ann[0][3]));assert all(ann[i][3+j]==(ann[0][3]if i==j else zero)for i in range(3)for j in range(3));print('FRESH_ORIGINAL_CANDIDATE_NIL_KERNELS_RECONSTRUCTED','seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);stage();solve,pnorm,info=prepare(E,P)
    def divide(c):return NativeQuadraticFraction(Q,Element(E,solve(c.a).values),Element(E,solve(c.b).values))
    canonical=[]
    for z in ann:
        raw=[total(z[k]*total(R[k][4*b+c]*eu[c]for c in range(4))for k in range(6))for b in range(4)];canonical.append([divide(c)for c in raw])
    assert all(not total(x*y for x,y in zip(row,v))for row in canonical for v in[up,a]);print('FRESH_CANONICAL_FULL_KERNEL_PRODUCTS_EXACT','seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);constraints=[]
    for tag,y in[('opposite_nil',um),('opposite_canonical',em)]:
        stage();rows=[]
        for z in ann:
            raw=[total(z[k]*total(R[k][4*b+c]*y[b]for b in range(4))for k in range(6))for c in range(4)];rows.append([divide(c)for c in raw])
        assert all(not total(x*y for x,y in zip(row,a))for row in rows);constraints.append({'target':tag,'original_left_contracted_quotient_after_P_division':[[enc(c)for c in row]for row in rows]});print('FRESH_SECONDARY_REQUIRED_KERNEL_EXACT',tag,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    report={'status':'EXACT_REMAINING_DIAGONAL_FOUR_NIL_PLANE_KERNEL_CYCLE_BY_REQUIRED_ORIGINAL_PRODUCTS','coefficient_basis':['1','U','U^2','S'],'canonical_formula':'epm=(1,0,h-n,(t+/-xi)/(2h));n=h+1+h^-1','a':[enc(c)for c in a],'ann':[[enc(c)for c in row]for row in ann],'canonical_quotient':[[enc(c)for c in row]for row in canonical],'secondary_required_kernel_constraints':constraints,'all_four_plane_kernel_inclusions_exact_minus_by_xi_conjugation':True,'candidate_input_sha256':hashlib.sha256((ROOT/INPUT).read_bytes()).hexdigest(),'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'scalar_Cramer':info(),'limits':['Actual closed rank lower bounds and two perfect pairings must still be supplied before AS adoption.','No full secondary quotient matrix,unproved nil-base descent,or completed fullAS4 claim.']};(ROOT/'work/first_I_diagonal_quadratic_direct_kernel_witnesses_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return B,E,Q,h,t,S,U,n,ii,R,W,P,up,um,eu,em,a,amin,ann,annmin,canonical,ff,source,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_direct_kernel_witnesses_STOP.json').write_text(json.dumps({'status':'DIRECT_REQUIRED_KERNEL_WITNESSES_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
