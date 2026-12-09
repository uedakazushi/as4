"""Small intrinsic primary rank and actual normalized-plane identities.

No AS assertion. Native returned coordinates100/40000bits, scalar zero
identities1600/250000bits,120s stages/600s/2GiB.
"""
import json,signal,time,resource,itertools
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda z:K(GaussianMultivariateFraction(K.native,z.real,z.imag,z.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda z:Element(G,[lift(x)for x in z.values]);WW=[[cv(z)for z in row]for row in W];RR=[[cv(z)for z in row]for row in R];nn=[[cv(z)for z in row]for row in ann];vp,vm,ee,ff=[list(map(cv,v))for v in[up,um,ep,em]];total=lambda xs:sum(xs,G.zero)
    def decode(c):
        pol=lambda data:B.context.from_dict({tuple(m):fmpq(v)for m,v in data});z=B(GaussianMultivariateFraction(B.native,pol(c['real']),pol(c['imag']),pol(c['den'])));return lift(z)
    aa=[Element(G,[decode(x)for x in c])for c in archive('research_inputs/first_I_diagonal_remaining_rational_nil_normalized_plane_candidate.json.gz')['a_scaled']];assert aa[0]==G.one and not aa[1]
    def right(v):return[[total(RR[k][4*b+c]*v[c]for c in range(4))for b in range(4)]for k in range(6)]
    M=right(vp);assert all(not total(row[k]*M[k][b]for k in range(6))for row in nn for b in range(4));assert all(nn[i][3+j]==(nn[0][3]if i==j else G.zero)for i in range(3)for j in range(3))
    partial=[[[total(vp[i]*WW[4*i+j][4*b+c]for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];KK=[[total(partial[j][b][c]*ee[c]for c in range(4))for j in range(4)]for b in range(4)];assert all(not total(KK[b][j]*v[b]for b in range(4))for j in range(4)for v in[vp,aa]);i,j=1,3;x=[KK[i][2]*KK[j][3]-KK[i][3]*KK[j][2],G.zero,KK[i][3]*KK[j][0]-KK[i][0]*KK[j][3],KK[i][0]*KK[j][2]-KK[i][2]*KK[j][0]];oldx=x;out,scale=primitive({4*k+l:c for k,z in enumerate(x)for l,c in enumerate(z.values)},K);x=[Element(G,[out[4*k+l]for l in range(4)])for k in range(4)];assert all(z*G(scale)==v for z,v in zip(x,oldx));print('INTRINSIC_PRIMARY_KERNELS_AND_PREPRIMITIVE_SCALAR_EXACT','seconds',time.monotonic()-start,flush=True);signal.alarm(120)
    for name,y in[('opposite_nil',vm),('opposite_parent',ff)]:
        raw=[[total(RR[k][4*b+c]*y[b]for b in range(4))for c in range(4)]for k in range(6)];quot=[[total(row[k]*raw[k][c]for k in range(6))for c in range(4)]for row in nn];assert all(not total(c*d for c,d in zip(row,aa))for row in quot);print('NORMALIZED_ACTUAL_PLANE_SECONDARY_KERNEL',name,'seconds',time.monotonic()-start,flush=True);signal.alarm(120)
    mat=[[M[k][b]for b in[0,2,3]]for k in[0,1,2]];D=G.zero
    for p in itertools.permutations(range(3)):
        z=G.one
        for k in range(3):z*=mat[k][p[k]]
        D+=(-1)**sum(p[k]>p[l]for k in range(3)for l in range(k+1,3))*z
    lam=nn[0][3];q=D.values[0]/lam.values[0];assert all(d==q*l for d,l in zip(D.values,lam.values));print('ACTUAL_NIL3_MINOR_IS_RECORDED_BASE_MULTIPLE_OF_LAMBDA','seconds',time.monotonic()-start,flush=True)
    factors=[]
    for name,z in[('primitive_functional_scalar',scale),('nil_minor_over_lambda',q)]:
        assert not z.imag
        for kind,p in[('num',z.real),('den',z.den)]:
            fac=p.factor();factors.append({'name':name,'part':kind,'unit':str(fac[0]),'factors':[[str(f),int(e)]for f,e in fac[1]]})
    poles=set()
    for z in aa:
        for c in z.values:
            for f,e in c.den.factor()[1]:poles.add(str(f))
    scales={};primitive_functionals={}
    for chart,rs in[(1,(1,3)),(3,(3,0)),(4,(0,'1+3'))]:
        r,s=[[KK[j][k]if isinstance(j,int)else KK[1][k]+KK[3][k]for k in range(4)]for j in rs];xx=[r[2]*s[3]-r[3]*s[2],G.zero,r[3]*s[0]-r[0]*s[3],r[0]*s[2]-r[2]*s[0]];pp,ss=primitive({4*k+l:c for k,z in enumerate(xx)for l,c in enumerate(z.values)},K);assert not ss.imag;scales[str(chart)]=encode(ss);primitive_functionals[str(chart)]=[[encode(pp[4*k+l])for l in range(4)]for k in range(4)]
    rawdata=json.loads((ROOT/'work/first_I_diagonal_remaining_rational_nil_intrinsic_raw_planes.json').read_text());checked=[]
    for candidate in rawdata['candidates']:
        if candidate['source_K_columns']not in[[1,3],[0,3],[0,'1+3']]:continue
        raw=[Element(G,[decode(c)for c in z])for z in candidate['a_raw']];assert all(raw[0]*v==z for v,z in zip(aa,raw));checked.append(candidate['source_K_columns'])
    assert len(checked)==3
    report={'status':'EXACT_INTRINSIC_PRIMARY_AND_NORMALIZED_SECONDARY_KERNELS_AND_NIL_MINOR_SCALAR_ONLY_NO_AS_CLAIM','normalized_plane':[[encode(c)for c in z.values]for z in aa],'all_direct_intrinsic_primary_and_original_secondary_kernel_products_exact':True,'all_three_ann_kernel_products_exact':True,'preprimitive_functional_scalar':encode(scale),'three_actual_pairing_cofactor_primitive_scalars':scales,'three_actual_pairing_primitive_functionals':primitive_functionals,'three_actual_raw_plane_proportionalities_checked':checked,'actual_right_nil3_minor':[encode(c)for c in D.values],'nil3_over_lambda':encode(q),'scalar_factorizations':factors,'all_actual_normalized_plane_poles':sorted(poles),'scalar_degrees':K.max_degrees,'actual_degrees':B.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_intrinsic_rank_probe.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
