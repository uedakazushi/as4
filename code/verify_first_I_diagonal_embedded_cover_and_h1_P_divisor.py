#!/usr/bin/env python3
"""All closed diagonal embedded K12 for t!=0 and the exact h1 Pzero divisor.

600s/2GiB,degree100/100000terms/40000bits;no closed AS inference.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h1_polynomial_plane import frame as h1_frame
from first_I_diagonal_quadratic_branch_plane_probe import compute as marker_plane
from first_I_diagonal_quadratic_polynomial_plane import frame as other_frame
from first_I_diagonal_h1_Plinear_resultants import compute as h1_P
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old1=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');old2=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');one=h1_frame();assert one==old1['original_polynomial_plane'];other=other_frame(marker_plane());signal.alarm(max(1,int(600-(time.monotonic()-start))));assert other==old2['pole_free_original_marker_plane'];encode=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
    # Exact common marker identities in all twelve ORIGINAL top coordinates.
    for literal,parameters,root,polyN in[(one,('n','t','S','F','W'),1,None),(other,('h','t','S','F','U'),None,True)]:
        C=fmpq_mpoly_ctx.get(parameters);a,t,S,F,last=C.gens();decode=lambda p:C.from_dict({tuple(m):fmpq(c)for m,c in p});v=[decode(p)for p in literal['top_coordinate_numerators']];u=t*v[5]-v[6]
        if root==1:n=a;assert v[3]==(n-2)*v[4]-2*u and v[8]==u and v[1]==2*((n-2)*v[4]-t*v[5]+u)
        else:
            h=a;N=h*h+h+1;assert h*v[3]==(N-2*h*h)*v[4]-2*h*u and v[8]==h*u and v[1]==2*((N-2*h*h)*v[4]-h*t*v[5]+h*u)
    C=fmpq_mpoly_ctx.get(('n','t','h','k'));n,t,h,k=C.gens();z=C.constant(0);A=lambda a:[[n-2*a,z,C.constant(-2)],[z,z,a],[2*a*(n-2*a),-2*a*t,2*a]];Ah,Ak=A(h),A(k);diff=[[Ak[i][j]-Ah[i][j]for j in range(3)]for i in range(3)];det=z
    for pm in itertools.permutations(range(3)):
        value=C.constant(1)
        for i,j in enumerate(pm):value*=diff[i][j]
        det+=(-1 if sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))%2 else 1)*value
    assert det==4*t*(h-k)**3;assert (n-3)**3*(n+1)==n**4-8*n**3+18*n*n-27
    r=h1_P();signal.alarm(max(1,int(600-(time.monotonic()-start))));B=fmpq_mpoly_ctx.get(('n','t'));n,t=B.gens();decode=lambda p:B.from_dict({tuple(m):fmpq(c)for m,c in p});L=n-t*t+1;G=2*n*n*t*t-9*n*n-6*n*t*t+30*n-t**4+8*t*t-25;R=[decode(a['projective_resultant_after_exact_A4_division'])for a in r['line_resultants']];expected=[-(n+1)**2*(t*t-4)**2*G/4,(n+1)**6*(n-3)**4*L**2/4,(n+1)**6*(n-3)**4*(t*t-4)**2*L**6/4];assert R==expected;product=(8*(n+1))**4*R[0]*R[1]*R[2];assert product==-64*(n+1)**18*(n-3)**8*(t*t-4)**4*L**8*G
    # Exact discriminant and rational parametrization of the new Pzero curve.
    a=2*n*n-6*n+8;b=-9*n*n+30*n-25;assert a*a+4*b==4*(n-3)**2*(n*n-1);assert G==-(t*t-a/2)**2+(n-3)**2*(n*n-1)
    E=fmpq_mpoly_ctx.get(('r','T'));rr,T=E.gens();N=rr*rr+1;expr=2*N*N*T*rr-9*N*N*rr-12*N*T*rr*rr+60*N*rr*rr-4*T*T*rr**3+32*T*rr**3-100*rr**3;value=expr.compose(rr,(rr-3)**2/2);assert not value;assert (2*n*n-6*n+8)*(n+1)+b-(n+1)**2==2*(n-1)*(n-3)**2
    pins=['code/first_I_diagonal_h1_Plinear_resultants.py','code/first_I_diagonal_h1_polynomial_plane.py','code/first_I_diagonal_quadratic_branch_plane_probe.py','code/first_I_diagonal_quadratic_polynomial_plane.py','certificates/first_I_diagonal_h1_flat_four_cover.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'];report={'status':'ALL_CLOSED_DIAGONAL_T_NONZERO_CONSTRUCTED_FLAT12_EMBEDDED_AND_H1_PZERO_DIVISOR_EXACT','fresh_both_original_polynomial_top_frames_and_all_marker_identities':True,'universal_six_by_six_plane_minor':{'rows':['v4','v5','t*v5-v6','v3','v8','v1'],'two_distinct_marked_roots':['h','k'],'determinant':'4*t*(h-k)^3','all_polynomial_coefficients_exact':True},'all_closed_distinct_root_planes_disjoint_for_n_not_minus1_3_and_t_nonzero':True,'abstract_flat12_cover_is_closed_embedded_in_original_P11':True,'no_A_or_h_plus_y_or_T2_exception_to_this_embedding':True,'fresh_original_h1_main_P_and_three_binary_projective_resultants':r,'h1_projective_cleared_P_resultant':encode(product),'h1_all_four_points_Punit_iff':'(T-4)*(n-T+1)*G(n,T)!=0,whereG=-T^2+(2n^2-6n+8)*T-9n^2+30n-25;n!=-1,3','G_T_discriminant':'4*(n-3)^2*(n^2-1)','G_rational_normalization':'n=(r^2+1)/(2*r),T=(r-3)^2/2;r!=0','G_and_T_n_plus1_intersection':'G(n,n+1)=2*(n-1)*(n-3)^2','no_full_closed_AS_conclusion_from_P_nonzero_alone':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['ThehquadraticbranchPzeroresultantandallclosedfullC_rank6remainunproved.','TheembeddedconstructedK12neednotexhaustalloriginalclosedcandidateswithouttheadditionalrank/necessityproof.','AllclosedASsufficiency/exhaustion/fullAS4remainOPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'diagonalembeddingandh1Pdivisorreplaymismatch'
