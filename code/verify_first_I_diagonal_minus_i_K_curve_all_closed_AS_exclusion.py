#!/usr/bin/env python3
"""Allclosed AS exclusion on the remaining h1 K curve, exact source.

Small quadratic coefficient field, original56x2 limb replay, and positive
QQ reciprocal Bezout. No extra removed closed parameter points.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_minus_i_K_curve_original_source import run as source
from first_I_diagonal_minus_i_K_curve_forward_P_triangle import run as triangle
from first_I_diagonal_minus_i_K_curve_P_backsub import run as backsub
from first_I_diagonal_minus_i_K_curve_P_integer_identity import run as replay
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_remaining_linear_marker_K_curve_all_closed_original_AS_exclusion.json.gz'
PRIOR='certificates/first_I_diagonal_minus_i_original_AS_support_on_two_explicit_parameter_curves.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));prior=archive(PRIOR)
 for p,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
 q=prior['fresh_generic_original_P_identities']['linear']['fresh_original15Q'];(ROOT/'work/first_I_diagonal_minus_i_parent_linear_marker_unsplit_fifteenQ.json').write_text(json.dumps(q,indent=2)+'\n');s=source();t=triangle();b=backsub();r=replay();signal.alarm(120);B=Field(*sp.symbols('n u'));n,u=map(B,B.parameters);T=(u+1/u)**2;K=(n-1)*T+(n-5)*(n+1);d=2*n+T-4;disc=T*T-4*T+36;assert d*d-disc==4*K;assert (4-T+d)/2==n
 def p(q):
  dd={int(m[0]):fmpq(v)for m,v in q};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
 X=fmpq_poly([0,1]);U=X*(X**4-1);g=fmpq_poly(list(map(fmpq,r['exact_QQ_reciprocal_Bezout_gcd'])));D=fmpq_poly(list(map(fmpq,r['actual_final_weight_denominator_lcm'])));DR=fmpq_poly(list(map(fmpq,r['actual_reciprocal_denominator'])));a=fmpq_poly(list(map(fmpq,r['exact_QQ_reciprocal_Bezout_s'])));bb=fmpq_poly(list(map(fmpq,r['exact_QQ_reciprocal_Bezout_t'])));assert a*D+bb*DR==g and g==(X-1)**5*(X+1)**5*(X*X+1);all_den=fmpq_poly([1])
 def walk(c):
  nonlocal all_den
  if isinstance(c,dict):
   if set(c)=={'real','imag','den'}:
    assert not c['imag'];dd=p(c['den']);all_den=all_den*(dd//all_den.gcd(dd));assert all_den.degree()<=24000 and all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in all_den.coeffs())
   else:
    for v in c.values():walk(v)
  elif isinstance(c,list):
   for v in c:walk(v)
 for key in['base_square','n','u','t','Q','actual_main_P']:walk(s[key])
 sf=all_den//all_den.gcd(all_den.derivative());assert(sf//sf.gcd(U)).degree()<=0
 # No inversion of the quadratic discriminant or d occurs at an endpoint.
 assert g.degree()==12 and D.degree()==189 and r['all56_times2_original_field_limb_integer_coefficient_replays_exact_zero'];total=s['native_products']+t['scalar_products']+b['scalar_products']+r['integer_products']+B.multiplications;assert total<1000000
 pins=[PRIOR,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_TWO_CURVE_AS_SUPPORT.tex','code/first_I_diagonal_minus_i_K_curve_original_source.py','code/first_I_diagonal_minus_i_K_curve_forward_P_triangle.py','code/first_I_diagonal_minus_i_K_curve_P_backsub.py','code/first_I_diagonal_minus_i_K_curve_P_integer_identity.py','code/exact_gaussian_multivariate_function.py','code/first_I_primitive_tower_rows.py'];out={'status':'ENTIRE_REMAINING_LINEAR_MARKER_K_CURVE_HAS_NO_ORIGINAL_TARGET_AS_AT_ANY_ALLOWED_CLOSED_POINT','base':prior['base'],'fresh_K_original15Q_and_P_source':s,'exact49_target_forward_summary':{k:t[k]for k in['parameters','base_square','selected_primitive_Q_times_variable_labels','small_pivot_variable_order','scalar_max_degree','scalar_products']},'fresh_backsub_positive_weights':b,'fresh_all56_times2_integer_coefficient_replay':r,'universal_actual_K_double_cover_identity':'(2n+t2-4)^2-(t4-4t2+36)=4*((n-1)t2+(n-5)(n+1));n=(4-t2+d)/2','all_closed_K_points_including_discriminant_zero_are_covered':True,'all_source_P_Q_and_discriminant_denominator_support_is_only_global_u_base_units':True,'actual_source_endpoint_denominator_lcm':list(map(str,all_den.coeffs())),'actual_reciprocal_gcd_exact':'(u-1)^5*(u+1)^5*(u^2+1)','closed_exclusion_logic':'For every original K-curve targetAS point chooseuwitht=u+1/uandd=2n+t2-4.ThefreshidentityP=sum Wjl*x_l*Qjholdsinbothquadraticfieldlimbsandall56coefficients,thereforealsospecializesatd=0wheneverD(u)!=0.No d ordiscriminant is inverted. ActualgeneratorJ from priorpreservesU/Punit/AS,n,t,dand sendsu->1/u. PositiveQQBezoutD,reciprocalDhasg=(u-1)^5(u+1)^5(u2+1),a globalbaseunit. HenceoneofthepointoractualJimagehasregularweightsandforcesP0,contradiction.','remaining_original_minus_i_AS_support':'Only quadraticmarker n=1+h+1/h and B(h,u)=0 from prior two-curve support theorem remains;h1 component entirely excluded on the stated base.','aggregate_native_scalar_integer_products':total,'limits':['Allclosed original K AS exclusion complete only on n!=-1,0,1,3;t(t2-4)unit and stated Punit targetAS scope.','Remaining quadraticmarker B curve,otherkappa,n0/n1,sourceexhaustion,otherformsandcompleteAS4remainOPEN.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};signal.alarm(0);assert time.monotonic()-st<600;print('PASS allclosed original minus-i linear-marker K AS exclusion','seconds',time.monotonic()-st,'products',total,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'allclosed K AS exclusion certificate mismatch'
