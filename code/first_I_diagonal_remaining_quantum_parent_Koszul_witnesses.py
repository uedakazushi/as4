"""Exact quantum parents and conjugate cofactor identities.

These supply the structural nil-rank lemma, avoiding pivot norm zeros.
Actual returned cofactor coordinates100/40000bits; scalar identities
1600/250000bits,120s stages/600s/2GiB. All original tensors are fresh.
"""
import json,signal,time,resource
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda c:Element(G,[lift(z)for z in c.values]);RR=[[cv(c)for c in row]for row in R];WW=[[cv(c)for c in row]for row in W];vp,vm,ee,ff=[list(map(cv,v))for v in[up,um,ep,em]];total=lambda xs:sum(xs,G.zero);ii=G(K(sp.I))
    bar=lambda z:Element(G,[c.conjugate()for c in z.values])
    def product(v,e):return[total(RR[k][4*b+c]*v[b]*e[c]for b in range(4)for c in range(4))for k in range(6)]
    for sign,v,e in[(1,vp,ee),(-1,vm,ff)]:assert not any(product(v,v));assert all(x==ii*y for x,y in zip(product(v,e),product(e,v)))
    assert all(bar(WW[4*a+b][4*c+d])==WW[4*b+a][4*d+c]for a in range(4)for b in range(4)for c in range(4)for d in range(4));w=lambda a,b,c,d:total(a[i]*b[j]*c[k]*d[l]*WW[4*i+j][4*k+l]for i in range(4)for j in range(4)for k in range(4)for l in range(4));part=[[[total(vp[i]*WW[4*i+j][4*b+c]for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];KK=[[total(part[j][b][c]*ee[c]for c in range(4))for j in range(4)]for b in range(4)];assert all(bar(KK[b][j])==-ii*KK[j][b]for b in range(4)for j in range(4));reports={}
    old=archive('certificates/first_I_diagonal_constructed_AS_finite_residue.json.gz');oldintr=old['fresh_original_kernel_cycle_and_scalar_ratios']
    for chart,rows in[(1,(1,3)),(3,(3,0)),(4,(0,'1+3'))]:
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));r,s=[[KK[b][j]if isinstance(b,int)else KK[1][j]+KK[3][j]for j in range(4)]for b in rows];x=[r[2]*s[3]-r[3]*s[2],G.zero,r[3]*s[0]-r[0]*s[3],r[0]*s[2]-r[2]*s[0]];assert all(not total(KK[b][j]*x[j]for j in range(4))for b in range(4));aa=list(map(bar,x));assert all(not total(KK[b][j]*aa[b]for b in range(4))for j in range(4));LL=[[total(part[j][b][c]*x[j]for j in range(4))for c in range(4)]for b in range(4)];assert all(not total(LL[b][c]*v[c]for c in range(4))for b in range(4)for v in[vp,ee]);assert all(not total(v[b]*LL[b][c]for b in range(4))for c in range(4)for v in[vm,ff]);Ka=[[total(part[j][b][c]*aa[c]for c in range(4))for j in range(4)]for b in range(4)];assert all(Ka[b][j]==ii*bar(LL[b][j])for b in range(4)for j in range(4));pp,sc=primitive({4*k+l:c for k,z in enumerate(x)for l,c in enumerate(z.values)},K);assert [[encode(pp[4*k+l])for l in range(4)]for k in range(4)]==oldintr['three_actual_pairing_primitive_functionals'][str(chart)];assert encode(sc)==oldintr['three_actual_pairing_cofactor_primitive_scalars'][str(chart)]
        def actual(z):return Element(E,[B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))for c in z.values])
        report={'raw_functional_cofactor_x':[[encode(c)for c in actual(z).values]for z in x],'raw_second_plane_a':[[encode(c)for c in actual(z).values]for z in aa],'a_equals_formal_Gaussian_conjugate_x_exact':True,'all_original_K_right_x_and_left_a_kernels_exact':True,'all_original_L_parent_kernels_exact':True,'secondary_Ka_equals_i_times_Gaussian_conjugate_L_exact':True,'primitive_functional_and_scale_match_adopted_global_norms':True};reports[str(chart)]=report;print('QUANTUM_PARENT_STRUCTURAL_FOUR_PLANE_IDENTITIES_EXACT','chart',chart,'seconds',time.monotonic()-start,flush=True)
    out={'status':'EXACT_QUANTUM_PARENT_AND_CONJUGATE_COFACTOR_KOSZUL_IDENTITIES_ALL_THREE_GLOBAL_CHARTS','both_nil_squares_zero_and_ve_equals_i_ev_in_all6_original_coordinates':True,'all256_actual_W_Gaussian_pair_swap_identities':True,'Kbar_equals_minus_i_Ktranspose_exact':True,'three_global_homogeneous_charts':reports,'scalar_degrees':K.max_degrees,'accepted_degrees':B.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_quantum_parent_Koszul_witnesses.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);print(out['status'],'seconds',time.monotonic()-start,flush=True);return out


if __name__=='__main__':run()
