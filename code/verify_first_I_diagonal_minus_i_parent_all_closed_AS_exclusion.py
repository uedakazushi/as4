#!/usr/bin/env python3
"""Allclosed exclusion of the original opposite-parent ratio kappa=-i.

Final B cubic: actual parity/unit clearing, positive two-critical-cubic
P identity, all56 polynomial quotient replays, actual J reciprocal
cover, and both finite QQ coefficient algebras with independent replays.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_minus_i_B_curve_even_polynomial_source import run as even
from first_I_diagonal_minus_i_B_curve_cubic_polynomial_source import run as cubic
from first_I_diagonal_minus_i_B_curve_two_cubic_positive_P import run as positive
from first_I_diagonal_minus_i_B_curve_P_integer_identity import run as replay
from first_I_diagonal_minus_i_B_curve_finite_pole_QQ_identity import run as finite
from first_I_diagonal_minus_i_B_curve_finite_pole_integer_replay import run as finiteReplay
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_parent_ratio_entire_closed_original_target_AS_exclusion.json.gz'
PRIOR='certificates/first_I_diagonal_minus_i_remaining_linear_marker_K_curve_all_closed_original_AS_exclusion.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));prior=archive(PRIOR)
 for p,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
 support=archive('certificates/first_I_diagonal_minus_i_original_AS_support_on_two_explicit_parameter_curves.json.gz');q=support['fresh_generic_original_P_identities']['quadratic']['fresh_original15Q'];(ROOT/'work/first_I_diagonal_minus_i_parent_quadratic_marker_unsplit_fifteenQ.json').write_text(json.dumps(q,indent=2)+'\n');ev=even();cu=cubic();po=positive();rr=replay();fins={};total=ev['native_products']+cu['native_products']+cu['algebra_products']+po['scalar_products']+po['algebra_products']+rr['integer_products']
 for label in['leading','n5half']:
  a=finite(label);b=finiteReplay(label);fins[label]={'fresh_positive_QQ_identity':a,'independent_original_polynomial_integer_replay':b};total+=a['native_products']+a['h_algebra_products']+a['s_algebra_products']+b['integer_products']
 signal.alarm(120);D=fmpq_poly(list(map(fmpq,rr['actual_final_weight_h_denominator_lcm'])));DR=fmpq_poly(list(map(fmpq,rr['actual_reciprocal_denominator'])));g=fmpq_poly(list(map(fmpq,rr['exact_QQ_reciprocal_Bezout_gcd'])));s=fmpq_poly(list(map(fmpq,rr['exact_QQ_reciprocal_Bezout_s'])));t=fmpq_poly(list(map(fmpq,rr['exact_QQ_reciprocal_Bezout_t'])));assert s*D+t*DR==g;X=fmpq_poly([0,1]);fp=X**3+X*X+X-1;fm=X**3-X*X-X-1;fn=2*X*X-3*X+2;U=X*(X-1)*(X+1)*(X*X+X+1)*(X*X+1);expected=fp*fm*(fn/2)**3*(X*X+1)**5*(X+1)**6*(X-1)**7*(X*X+X+1)**7;assert g==expected;assert g.degree()==49 and D.degree()==100
 def reciprocal(p):return fmpq_poly(list(reversed(p.coeffs())))
 assert reciprocal(fp)==-fm and reciprocal(fm)==-fp and reciprocal(fn)==fn;sf=g//g.gcd(g.derivative());assert(sf//sf.gcd(U*fp*fm*fn)).degree()<=0;assert total<1000000
 pins=[PRIOR,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_K_CURVE_ALL_CLOSED_AS_EXCLUSION.tex','code/first_I_diagonal_minus_i_B_curve_even_polynomial_source.py','code/first_I_diagonal_minus_i_B_curve_cubic_polynomial_source.py','code/first_I_diagonal_minus_i_B_curve_two_cubic_positive_P.py','code/first_I_diagonal_minus_i_B_curve_P_integer_identity.py','code/first_I_diagonal_minus_i_B_curve_finite_pole_QQ_identity.py','code/first_I_diagonal_minus_i_B_curve_finite_pole_integer_replay.py','code/first_I_diagonal_L_zero_remaining_cubic_tensor.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py'];out={'status':'ENTIRE_ORIGINAL_MINUS_I_PARENT_RATIO_TARGET_AS_EXCLUDED_AT_ALL_CLOSED_POINTS_OF_STATED_DIAGONAL_BASE','base':prior['base'],'fresh_actual_original_Q_P_even_polynomial_descent':ev,'fresh_actual_B_cubic_polynomial_source':cu,'fresh_positive_two_critical_cubic_P_weights':po,'fresh_all56_original_B_polynomial_quotient_replays':rr,'fresh_both_finite_QQ_positive_identities_and_independent_replays':fins,'actual_reciprocal_gcd_exact_factorization':'fplus*fminus*(h2-3h/2+1)^3*(h2+1)^5*(h+1)^6*(h-1)^7*(h2+h+1)^7;fplus=h3+h2+h-1,fminus=h3-h2-h-1','all_final_nonunit_poles_closed_without_new_exceptions':True,'closed_B_exclusion_logic':'OriginalASonBmapsviaunitphasesx0=u*y0,x3=u*y3tos=u2andtheunit-clearedpolynomialoriginal15QandP*.ThepositiveP*identityisindependentlyreplayedatall56originalphasecoefficientsasapolynomialmultipleofB,soitsfinaluseinvertsneithermoniccubicchartleadingnordiscriminant.ItsactualweightD(h)degree100andreciprocaladmitpositiveQQBezoutwithgdegree49. Outsidebaseunits,grootsonlyfplus,fminus,fn. Awayfromthese,originalpointoractualJimage(h,u)->(1/h,1/u)hasDunitandforcesP*0contrarytoPunit.At fplus,the3x2=6dimQQcoefficientalgebracarriesanexactpositiveidentityverifiedinall336QQcoefficientsandindependentlyall56originalpolynomialremainders;itcoversalls-rootsofBsinceitsquadraticleadingisaunitmodfplus.At fminus,useactualJto fplus. At fn=2h2-3h+2,n5/2,Bhasexcludedcomponents+1andallallowedpointsarecoveredbythe2x2=4dimQQcoefficientalgebra;itspositiveidentityisreplayedinall224QQcoefficientsandindependentlyall56polynomialremainders.ThusALLBpointsareexcluded.Joiningpriorallclosedh1Kexclusionandtheearlierallclosedparent/BpointatlasleavesNO originaltargetASwithintrinsicparentkappa=-i onthestatedbase.','closed_specializations':'All monic-leading poles and possible cubic/quadratic discriminant collisions are covered by final polynomial identities or explicit finite coefficient algebras; no generic-to-closed rank inference.','aggregate_native_scalar_algebra_integer_products':total,'limits':['The conclusion excludes kappa=-i;it does not prove all intrinsicparentratios equal+i.','Base n!=-1,0,1,3;t(t2-4)unit andoriginalPunit targetAS scope retained;n0/n1,otherkappa,sourceexhaustion,otherforms andcompleteAS4remainOPEN.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};signal.alarm(0);assert time.monotonic()-st<600;print('PASS allclosed original opposite-parent ratio AS exclusion','seconds',time.monotonic()-st,'products',total,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'allclosed opposite-parent AS exclusion certificate mismatch'
