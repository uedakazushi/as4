#!/usr/bin/env python3
"""Exclude all constructed h1 Pzero;complete AS iff Punit on h1/L0/M0/n0.

Actual rank4 tensors and six positive polynomial cubic syzygies,allclosed
original rank-upper extension,three Pf line resultants,and complete zero
locus coverage.600s/2GiB/120s stages,all retained coefficient/cell caps.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from first_I_diagonal_LM_zero_Pzero_tensor import construct as rational_tensor
from first_I_diagonal_G_zero_Pzero_positive_polynomial_kernel import run as positive_kernel
from first_I_diagonal_h1_G_zero_balanced_tensors import construct as G_tensor
from first_I_diagonal_h1_L_zero_tensors import construct as L_tensor
from first_I_diagonal_n_zero_cubic_symmetry import compute as cubic_symmetry
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_constructed_Pzero_h1_LM_nzero_exclusion.json.gz'


def actual_poles(B,matrices,allowed):
    poles=set()
    def walk(c):
        if hasattr(c,'raw'):
            d=c.den.to_dict();q=fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)]);assert q;q=q//q.gcd(q.derivative());q/=q.leading_coefficient();assert not allowed%q,'actual original entry has an unaccounted pole';poles.add(tuple(map(str,q.coeffs())))
        elif isinstance(c,(list,tuple)):
            for x in c:walk(x)
    walk(matrices);return[list(q)for q in sorted(poles)]


def rank_four():
    out=[];x=fmpq_poly([0,1]);allowed=x*(x**4-1)
    for mode in['L','M','Lh1']:
        B,u,h,t,n,v,C,R,W,r=rational_tensor(mode);assert r['full_C_rank']==4 and r['symmetric_projection_rank']==3;r['actual_full_C']=[[encode(c)for c in row]for row in C];r['all_original_C_W_top_poles_in_declared_base']=actual_poles(B,[C,W,v],allowed);r['all_closed_upper_bound']='Every5minor of actualC vanishes overQQ(i)(u),hence identically in the regular original base ring.Therefore every closed fiber hasmiddleflatteningrank<=4,including zeros of the temporary RREF pivots.No closed ranklower bound is inferred.';out.append(r)
    return out


def G_regular_original_source():
    B,F,E,r,one,n,eta,rho,v,C,W,R,P,src=G_tensor('Pzero');assert not P
    def scalar(c):assert not c.a.b and not c.b;return c.a.a
    C=[[scalar(c)for c in row]for row in C];W=[[scalar(c)for c in row]for row in W];v=[scalar(c)for c in v];x=fmpq_poly([0,1]);allowed=x*(x+1)*(x-3)*(x*x-6*x+1);poles=actual_poles(B,[C,W,v],allowed);rr=B(B.parameters[0]);w0=(rr**4-8*rr**3+2*rr*rr-4*rr+1)/(4*rr*rr*(rr-3));assert v[4]==-B.one/2 and v[5]==B.one and v[11]==w0
    return{'actual_original_balanced_source':src,'all_actual_top_C_W_poles':poles,'base_unit_product':list(map(str,allowed.coeffs())),'actual_theta_zero_Wbar':encode(w0),'original_source_regular_on_all_allowed_G0':True,'all_closed_cubic_upper_bound_logic':'Sixindependentkernels give genericrank<=42for48cubicrowsfrom6actualindependentWrows.The whole128-roworiginalcubicsource hasthesamegenericspan.All43minors ofthatREGULARoriginalsourcevanishidentically,hence everyallowedclosedfiberhasrank<=42.No pivotdenominator must be inverted at a closedfiber.','target_exclusion':'If actualWrank<6,targetmiddleflatteningfails.If rank6,the derivative quadratic algebra hasA3>=22,where targetHilbertneeds20.TargetAS finite minimalresolution forcesexactlysixquadraticrelations,so noextra cubicrelationscanrepairthis.'}


def h1_global_zero_support_and_G_point():
    old=archive('certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz')['fresh_original_h1_main_P_and_three_binary_projective_resultants'];B=fmpq_mpoly_ctx.get(('n','t'));n,t=B.gens();zero=B.constant(0);one=B.constant(1);dec=lambda q:B.from_dict({tuple(m):fmpq(c)for m,c in q});T=t*t;L=n+1-T;G=-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25;expected=[-(n+1)**2*(T-4)**2*G/4,(n-3)**4*(n+1)**6*L*L/4,(n-3)**4*(n+1)**6*(T-4)**2*L**6/4];resultants=[]
    for j,rec in enumerate(old['line_resultants']):
        a,b,c=map(dec,rec['cleared_binary_quadrics'][0]);d,e,f=map(dec,rec['cleared_binary_quadrics'][1]);M=[[a,b,c,zero],[zero,a,b,c],[d,e,f,zero],[zero,d,e,f]];det=zero
        for pm in itertools.permutations(range(4)):
            q=one
            for i,k in enumerate(pm):q*=M[i][k]
            det+=(-1 if sum(pm[i]>pm[k]for i in range(4)for k in range(i+1,4))%2 else 1)*q
        R=dec(rec['projective_resultant_after_exact_A4_division']);assert det==dec(rec['cleared_binary_resultant'])and det==dec(rec['coefficient'])**4*R and R==expected[j];resultants.append(rec)
    ns,ts,S,F,W=sp.symbols('n t S F W');vs=[ns,ts,S,F,W];ev=lambda q:sum(sp.Rational(c)*sp.prod(a**e for a,e in zip(vs,m))for m,c in q);lines=[sp.expand(ev(q))for q in old['lines']];assert not sp.expand(ev(old['original_denominator_cleared_P'])-8*(ns+1)*sp.prod(lines));assert lines[0]==2*S+ts*F
    r,z=sp.symbols('r z');N=(r*r+1)/(2*r);TT=(r-3)**2/2;D=r*r-6*r+1;w0=(r**4-8*r**3+2*r*r-4*r+1)/(4*r*r*(r-3));hh=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');qs=[];original=[]
    for q in hh['source_conics']:
        v=0;ov=0
        for m,cs in q:
            for(a,b),c in cs:
                ex=b+m[0]+m[2];assert ex%2==0;v+=sp.Rational(c)*N**a*TT**(ex//2)*(-sp.Rational(1,2))**m[0]*z**m[2];ov+=sp.Rational(c)*ns**a*ts**b*S**m[0]*F**m[1]*W**m[2]
        qs.append(sp.factor(v));original.append(ov)
    assert not sp.cancel(qs[1]+(r-3)**2*D*(z-w0)/8);assert all(not sp.cancel(q.subs(z,w0))for q in qs);assert original[0].subs({S:0,F:0,W:1})==sp.Rational(1,2)
    rs=(ts*ts-4)/(ns-3);GG=-ts**4+(2*ns*ns-6*ns+8)*ts*ts-9*ns*ns+30*ns-25;assert not sp.cancel((2*rs*ns-rs*rs-1)*(ns-3)**2-GG);assert not sp.cancel((2*ts*ts-(rs-3)**2)*(ns-3)**2-GG);assert sp.cancel(TT-4-D/2)==0 and sp.cancel(N+1-(r+1)**2/(2*r))==0 and sp.cancel(N-3-D/(2*r))==0
    return{'fresh_all3_original4by4_resultants_and_exact_content_divisions':resultants,'original_P_factorization':old['lines'],'all_h1_Pzero_base_support':'L0 unionG0,fromthe threeglobalprojectiveresultants,withno additional chartdenominator condition.','G0_inverse_parameter':'r=(T-4)/(n-3),n=(r2+1)/(2r),T=(r-3)2/2;both reverseidentitieshave numeratorG,checkedexactly.','theta0_no_infinity_point':'2S+tF=0andF0wouldgive[0:0:1],which fails the firstconicwithvalue1/2.','balanced_theta0_conics':list(map(str,qs)),'G0_theta0_unique_point':'The secondconicis exactly-(r-3)^2(r2-6r+1)(z-w0)/8,a UNIT times(z-w0)throughouttheG0base.Sothis is theunique theta0 geometricpoint,including allramification/specialvalues.','w0':str(w0),'L0_curve_full_zero_coverage':'The fullh1quartic splitskappa=+/-t(T-4).Plus hasP0 andtheta2=T-4,the entire two-pointfamilyparameterizedbyu+u^-1=t andtheta=u-u^-1.Minus hasP=-t4(T-4)3rho/4,rho2=-(T-4)(T-2)/2;itsPzerocanonlyoccuratT2,rho0,whichhas theta0andliesonG0,alreadyexcluded.'}


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();four=rank_four();stage();kernel=positive_kernel();stage();regular=G_regular_original_source();stage();support=h1_global_zero_support_and_G_point();branches=[]
    for mode in['kappa_plus','kappa_minus']:
        stage();B,F,E,t,tt,n,xi,rho,v,C,W,R,P,src=L_tensor(mode)
        if mode=='kappa_plus':assert not P
        else:assert P==-tt**4*(tt*tt-4)**3*rho/4
        branches.append(src)
    stage();sym=cubic_symmetry();assert sym==archive('certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz');pins=['code/first_I_diagonal_LM_zero_Pzero_tensor.py','code/first_I_diagonal_G_zero_Pzero_positive_polynomial_kernel.py','code/first_I_diagonal_h1_G_zero_balanced_tensors.py','code/first_I_diagonal_h1_L_zero_tensors.py','code/first_I_diagonal_n_zero_cubic_symmetry.py','certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz','certificates/first_I_diagonal_h1_flat_four_cover.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_L_zero_all_constructed_individual_Punit_AS.json.gz','certificates/first_I_diagonal_M_zero_all_constructed_individual_Punit_AS_and_uniform_Aut.json.gz','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz','certificates/first_I_diagonal_n_zero_T2_original_14_candidates_12_target_AS.json.gz','research_inputs/first_I_diagonal_Pzero_rank_and_positive_cubic_kernel_WIP.json.gz','research/proofs/FIRST_I_DIAGONAL_N_ZERO_T2_EXHAUSTION_AND_ALL_CLOSED_TARGET_AS.tex'];out={'status':'ALL_CLOSED_CONSTRUCTED_H1_PZERO_TARGET_EXCLUSION_AND_AS_IFF_PUNIT_ON_H1_L0_M0_n0_COMPLETE','base':'n!=-1,3,t(T-4)!=0,T=t2,charzero algclosed,bothscalarNakayamasigns','three_actual_rank4_rational_families':four,'G0_six_positive_polynomial_cubic_syzygies':kernel,'G0_all_closed_regular_original_source_rank_upper_extension':regular,'global_h1_Pzero_support_and_complete_geometric_cover':support,'fresh_original_L0_two_branch_P_reports':branches,'fresh_full_n0_actual_cubic_symmetry_replay':sym,'all_closed_h1_result':'On theENTIREconstructedh1cover,targetAS iff individualPunit;everyPzero point is excluded.Rank4onL0plus;G0theta0has actualcubicrank<=42andA3>=22,notASwithtargetHpoly4.','all_closed_L0_M0_result':'OnL0n=T-1andM0(n-1)^2=T,theENTIREconstructedcover has targetAS iff individualPunit.ForT1/n0 useh1andschemeS3;else fullflat4remainingmarker minusglobalPunitcubic3 leavesexactlyonePzero geometricpoint,the displayedrank4section.Allpreviouspointcounts/iso/Aut125/126nowdescribeallconstructedtargetAS,notonlytheunitpart.','all_closed_nzero_result':'ENTIREconstructedn0cover targetAS iff individualPunit,byactualS3schemeactionandP invariance.Allcounts/iso/Aut124retained.OriginalcandidatePzeroexhaustionoutsideconstructedcoverisnotasserted.','all_closed_iso_Aut':'Retained full12actualgeneratormatrixcriterion anduniformAutGm126 applytoallthe nowclassifiedconstructedASpoints.No nonidentityunipotents,identitycentralizerGm.','old_stops_preserved':'RFdegree102/101 andprimitivepolynomialreturneddegree122remainWIPstops.Newmethod usesdegree8polynomialQQcoefficientlinearization andalloriginalrowreplay;no fieldcoordinate capincreased.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Completes constructedh1/L0/M0/n0 targetAS iffPunit.','Originalwholecandidateexhaustion onL0/M0 andPzerooutsideconstructedcover,remainingothermarkerregions/forms/globalAS4remainOPEN.','G0A3>=22 excludesonlythe specified targetHpoly4;no generalregularityclaimforotherHilbertseries.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS all constructed h1 Pzero exclusion and ASiffPunit on h1/L0/M0/n0','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'constructedPzero exclusion/allclosedASiffPunit mismatch'
