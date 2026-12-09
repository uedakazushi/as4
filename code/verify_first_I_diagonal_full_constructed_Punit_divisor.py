#!/usr/bin/env python3
"""Exact closed Punit parameter divisor for all12 constructed diagonal points.

The canceled Macaulay algorithm retains every original degree/time/bit
bound and proves a polynomial resultant identity at the old extraneous
poles too. Punit is not by itself asserted to imply closed AS regularity.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_quadratic_full_P_resultants import compute as other_P
from verify_first_I_diagonal_embedded_cover_and_h1_P_divisor import compute as first_P
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=first_P();assert a==archive('certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz');b=other_P();signal.alarm(max(1,int(600-(time.monotonic()-start))));C=fmpq_mpoly_ctx.get(('h','t'));h,t=C.gens();decode=lambda p:C.from_dict({tuple(m):fmpq(c)for m,c in p});N=h*h+h+1;Mn=(h*h+1)**2-h*h*t*t;Ln=h*h+(2-t*t)*h+1;Hn=N**3+h*(t*t-9)*N*N+h*h*(15-3*t*t)*N+h**3*(t**4-8*t*t+25);R1=decode(b['linear_factor_projective_resultant']);R2=decode(b['quadratic_Macaulay_resultant']['projective_resultant']);assert R1==4*h**10*(h+1)**6*(h-1)**10*Mn*Ln;assert R2==16*h**28*(h+1)**4*(h-1)**12*(t*t-4)**4*Mn**3*Ln**3*Hn
    P=fmpq_mpoly_ctx.get(('n','T'));n,T=P.gens();L=n-T+1;M=(n-1)**2-T;G=-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25;H=T*T+(n*n-3*n-8)*T+n**3-9*n*n+15*n+25;D=(T-4)*L*M*G*H;assert list(map(int,D.degrees()))==[8,7];assert D.gcd(D.derivative(0)).gcd(D.derivative(1))==P.constant(1)
    factors=[T-4,L,M,G,H]
    for i,x in enumerate(factors):
        for y in factors[i+1:]:assert x.gcd(y)==P.constant(1)
    assert (n*n-3*n-8)**2-4*(n**3-9*n*n+15*n+25)==(n-3)**2*(n*n-4*n-4);assert n**3-9*n*n+15*n+25==(n-5)**2*(n+1)
    # Exact rational parametrization of H(n,t^2)=0,with all denominators cleared.
    Z=fmpq_mpoly_ctx.get(('z',));z=Z.gens()[0];den=z*z+1;num=-(z**4+1);tn=z*(z*z+3);HH=tn**4+(num*num-3*num*den-8*den*den)*tn*tn+num**3*den-9*num*num*den*den+15*num*den**3+25*den**4;assert not HH
    encode=lambda q:[[list(map(int,m)),str(c)]for m,c in sorted(q.to_dict().items())];pins=['code/first_I_diagonal_quadratic_P_canceled_Macaulay.py','code/first_I_diagonal_quadratic_full_P_resultants.py','code/verify_first_I_diagonal_embedded_cover_and_h1_P_divisor.py','certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','research_inputs/first_I_diagonal_quadratic_Macaulay_degree100_STOP_WIP.json.gz'];report={'status':'ALL_CLOSED_CONSTRUCTED_DIAGONAL12_MAIN_P_UNIT_EXACT_EXPLICIT_BIDEGREE8_7_DIVISOR','base_domain':'n!=-1,3,t!=0,T=t^2;firstformadditionallyT!=4','closed_embedded_flat12_and_h1_resultants_freshly_verified':True,'fresh_other_branch_main_P_linear_times_quadratic_and_projective_resultants':b,'all_unit_and_extraneous_factors_exactly_accounted_for':True,'all_old_extraneous_determinant_poles_included_by_polynomial_identity':True,'diagonal_divisor_factors':{'Tminus4':encode(T-4),'L':encode(L),'M':encode(M),'G':encode(G),'H':encode(H)},'expanded_squarefree_parameter_divisor':encode(D),'divisor_bidegree':[8,7],'all12_constructed_geometric_points_Punit_iff_D_nonzero':True,'if_D_zero_at_least_one_constructed_Pzero_point_exists':True,'H_T_discriminant':'(n-3)^2*(n^2-4*n-4)','H_constant_term':'(n-5)^2*(n+1)','H_rational_parametrization_in_original_t':'n=-(z^4+1)/(z^2+1),t=z*(z^2+3)/(z^2+1);denominator!=0','all_H_parametrization_polynomial_coefficients_exact':True,'prior_Bareiss_degree100_stop_preserved':True,'successful_algorithm':'BeforeeachBareissproduct,computecommon=gcd(gcd(pivot*entry,last),gcd(left*right,last))bycrossgcdswithoutformingtheproducts.Cancelitfromeachproductandlastfirst;verifyallfourreconstructionsandthefinalexactdivision.Degree100/time120/whole600/2GiB/40000bitunchanged.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['NoNONASconclusionfromPzeroalone;possiblepositivecommutatorASidentificationsremainseparate.','PunitconstructedclosedpointsarenotyetallprovedASandoriginalclosedexhaustionremainsOPEN.','OtherformsandfullAS4remainOPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'diagonalallconstructedPunitdivisorreplaymismatch'
