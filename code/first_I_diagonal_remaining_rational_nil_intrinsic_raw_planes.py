"""Intrinsic left-kernel cofactor planes, bypassing the nil ann basis.

Positive candidates and actual scalar norms only; no AS claim. Actual
coordinates100/40000bits,scalar1600/250000bits,120s/600s/2GiB.
"""
import itertools,json,signal,time,resource
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_remaining_rational_nil_mixed_norm_probe import determinant
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda c:Element(G,[lift(z)for z in c.values]);WW=[[cv(c)for c in row]for row in W];vp,ee=[list(map(cv,v))for v in[up,ep]];total=lambda xs:sum(xs,G.zero);KK=[[total(vp[i]*WW[4*i+j][4*b+c]*ee[c]for i in range(4)for c in range(4))for j in range(4)]for b in range(4)];records=[]
    for cols in list(itertools.combinations(range(4),2))+[(0,'1+3')]:
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));r,s=[[KK[b][j]if isinstance(j,int)else KK[b][1]+KK[b][3]for b in range(4)]for j in cols];araw=[r[2]*s[3]-r[3]*s[2],G.zero,r[3]*s[0]-r[0]*s[3],r[0]*s[2]-r[2]*s[0]]
        if not any(araw):continue
        p,sc=primitive({4*j+k:c for j,z in enumerate(araw)for k,c in enumerate(z.values)},K);aa=[Element(G,[p[4*j+k]for k in range(4)])for j in range(4)];assert all(not total(KK[b][j]*aa[b]for b in range(4))for j in range(4));actual=[]
        for z in aa:actual.append(Element(E,[B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))for c in z.values]))
        chi=aa[0];assert chi;mat=list(map(list,zip(*[(chi*b).values for b in G.basis])));v=determinant(mat,K);assert v;g=v.real.gcd(v.imag);re,im=v.real//g,v.imag//g;pieces=[]
        for name,pol,outer in[('Gaussian_content',g,2),('QQ_primitive',re*re+im*im,1),('den',v.den,1)]:
            K.bound(GaussianMultivariateFraction(K.native,pol,K.native.polynomial_zero,K.native.polynomial_one));unit,ff=pol.factor();rebuilt=K.native.polynomial_one*unit
            for f,e in ff:rebuilt*=f**int(e)
            assert rebuilt==pol;pieces.append({'name':name,'outer_power':outer,'unit':str(unit),'factors':[[str(f),int(e)]for f,e in ff]})
        native_degree=[max((int(d)for z in actual for c in z.values for poly in[c.real,c.imag,c.den]for k,d in enumerate(poly.degrees())if k==j),default=0)for j in range(2)];record={'source_K_columns':list(cols),'a_raw':[[encode(c)for c in z.values]for z in actual],'actual_degrees':native_degree,'preprimitive_base_scale':encode(sc),'a0_norm4':encode(v),'a0_QQ_factored_norm':pieces};records.append(record);print('INTRINSIC_RAW_PLANE_AND_ACTUAL_A0_NORM',cols,'degrees',native_degree,'factors',[(p['name'],[(len(f),e)for f,e in p['factors']])for p in pieces],'seconds',time.monotonic()-start,flush=True)
    report={'status':'EXACT_INTRINSIC_LEFT_KERNEL_RAW_PLANE_COFACTORS_AND_ACTUAL_A0_NORMS_NO_AS_CLAIM','candidates':records,'scalar_degrees':K.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_intrinsic_raw_planes.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);return report


if __name__=='__main__':run()
