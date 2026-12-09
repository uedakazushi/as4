"""All h=0 AS exclusion from actual J and two true n-linear references.

Only the genuine unit coordinates q,z and the original intrinsic kappa are
used. No solver, norm of an unknown unit, or new fixed weight input is used.
"""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,finish
from verify_first_I_diagonal_qplus_h_zero_n_leading_unit import CERT as BASE241
from verify_first_I_diagonal_qplus_h_zero_A_pm_one_exclusion import CERT as BASE240
from verify_first_I_diagonal_qplus_h_zero_reference_Z_constant_unit import CERT as BASE239
from verify_first_I_diagonal_qplus_h_zero_Z_unit import CERT as BASE238
from verify_first_I_diagonal_qplus_actual_J_h_covariance import CERT as BASE237

ANCESTORS=[(BASE241,'fresh241_whole_n_leading_phase_unit_and_closed_n_leading_zero_AS_empty_sha256'),(BASE240,'fresh240_whole_closed_A_pm_one_AS_empty_and_global_s_minus_r_squared_unit_sha256'),(BASE239,'fresh239_whole_reference_constant_E_unit_and_explicit_Z_inverse_sha256'),(BASE238,'fresh238_whole_closed_Z_zero_AS_empty_and_global_h_zero_Z_unit_sha256'),(BASE237,'fresh237_whole_actual_J_h_covariance_and_reflected_n_five_sha256')]


def matched_actual_J(previous):
 chain=[]
 for path,key in ANCESTORS:
  p=archive(path);digest=hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest();assert previous[key]==digest;chain.append({'path':path,'matched_key':key,'sha256':digest});previous=p
 assert previous['actual_J_preserves_h_zero_entire_original_AS_domain'];phase=previous['fresh_all_original_raw_phase_J_backmaps_triangular_unit_involution_h_b_Z_covariance'];assert phase['all48_original_raw_phase_backmaps_native_exact']and phase['all16_original_phase_involution_coefficients_native_exact']and phase['h_zero_entire_original_AS_domain_is_preserved_by_actual_J'];return chain


def chart():
 c=Closed();c.a=a=arithmetic(('s','r','q','z','k'));s,r,q,z,k=a.C.gens();c.k=k;c.f=k*k+2*k-1;oldbound=a.bound
 def weight(m):return 2*int(m[0])+int(m[1])+6*int(m[2])+2*int(m[3])
 def bound(P):
  P=oldbound(P)
  for m in P.to_dict():assert weight(m)<=100 and int(m[1])+2*int(m[2])+2*int(m[3])<=100
  return P
 a.bound=bound;a.units=[s,s-1,s+1,r,r-1,s-r,s-r*r,q,q+1,z,z+1,q+z+1];return c


def actual_unit_chart_and_original_n_reference(previous):
 st=time.monotonic();signal.alarm(120);chain=matched_actual_J(previous);assert previous['actual_E_ell_leading_phase_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];c=chart();a=c.a;s,r,q,z,k=a.C.gens();D=a.bound(s-r);D0=a.bound(s-r*r);wg=a.norm(k*D*z,r*(r-1));lg=a.norm(D*D0*q,s*r*(1+z));V=c.add(a.poly(D),c.mul(a.poly((k+2)*r*(r-1)),wg));assert V==a.poly(D*(1+z));assert not c.sub(c.mul(a.norm((k+2)*r*(r-1),D),wg),a.poly(z))[0];assert not c.sub(c.mul(a.norm(s*r*(1+z),D*D0),lg),a.poly(q))[0];Hg=c.add(a.poly(D*D0),c.mul(a.poly(s*r),lg));assert Hg==a.norm(D*D0*(q+z+1),z+1);Eg=c.add(a.poly(D*D*D0),c.mul(c.mul(a.poly(s*r),lg),V));assert Eg==a.poly(D*D*D0*(q+1))
 src=previous['fresh_global_E_image_actual_ell_linear_coefficients_and_positive_original_n_graph'];old=arithmetic(('s','r','l','w','k'));out=[];records=[]
 for name in ['actual_reference_n_constant','actual_reference_n_leading']:
  P=old.bound(fmpq_mpoly(src[name],old.C));F=a.Z
  for m,v in P.to_dict().items():
   T=a.poly(a.bound(a.C.constant(v)*s**int(m[0])*r**int(m[1])*k**int(m[4])))
   for _ in range(int(m[2])):T=a.mul(T,lg)
   for _ in range(int(m[3])):T=a.mul(T,wg)
   F=a.add(F,T)
  a.unit(F[1]);fq,red=divmod(F[0],c.f);assert a.bound(a.pmul(fq,c.f)+red)==F[0];R=a.norm(a.bound(red),F[1]);out.append(R);records.append({'actual_source_name':name,'actual_full_k_before_reduction_fraction':a.encode(F),'actual_full_k_minpoly_quotient':str(fq)})
 rr,ww=c.normalize(out,[a.O]);assert all(F[1]==a.o for F in rr);BB,AA=rr[0][0],rr[1][0];assert AA.degrees()[2]<=0 and BB.degrees()[2]<=1;assert sum(len(F.to_dict())for F in [AA,BB])<=100000
 U=a.bound(((4-9*k)*(s-r)**2*z+(r-1)*((1-k)*s*s+k*s*r+(5*k-2)*s+(1-5*k)*r))/4);assert a.pmul(s*r*z*(z+1),U)==AA;UJ=a.bound(a.C.from_dict({(2-int(m[0]),2-int(m[1]),int(m[2]),int(m[3]),int(m[4])):v for m,v in U.to_dict().items()}));delta=a.bound((3*k-1)*(r-1)*(s-1)*(s-r)/2);assert a.bound(UJ-U)==delta
 return finish(a,st,{'actual_matched_fresh242_to237_original_J_hash_chain':chain,'actual_coordinate_names':['s','r','q','z','k'],'actual_forward_coordinate_definitions':['z=(k+2)*r*(r-1)*(b/Z)/(s-r)','q=s*r*ell*(1+z)/((s-r)*(s-r*r))'],'actual_inverse_w_graph':a.encode(wg),'actual_inverse_ell_graph':a.encode(lg),'actual_all_known_AS_chart_units':list(map(str,a.units)),'actual_all_native_two_way_unit_graphs_and_E_H_images':True,'actual_full_original_n_reference_substitution_records':records,'actual_known_unit_original_reference_row_scale':a.encode(ww[0]),'actual_true_n_leading':str(AA),'actual_true_n_constant':str(BB),'actual_compact_primitive_n_leading_U':str(U),'actual_compact_U_reflection_difference_known_unit':str(delta),'logical_bridge':'Actualunitcoordinatesunder242: zfromwunit, z+1=V/(s-r)unit, qfromellunit, q+1=4Eprimitive/Cunit, q+z+1=H(z+1)/((s-r)(s-r²))unit. OriginaltrueAn*n+Bnreferencefromfresh242substitutedwithFULLk<=3beforef, thenonlyknownunitsremoved. An=srz(z+1)U; explicitUreciprocitydifferenceis(3k-1)(r-1)(s-1)(s-r)/2. Noextraall15globalnmodule/GF/unknownNormneeded.'})


def actual_J_positive_reference_unit_cross(source):
 st=time.monotonic();signal.alarm(120);c=chart();a=c.a;s,r,q,z,k=a.C.gens();wg=a.decode(source['actual_inverse_w_graph']);lg=a.decode(source['actual_inverse_ell_graph']);sg=a.norm(a.o,s);rg=a.norm(a.o,r);DJ=c.sub(sg,rg);D0J=c.sub(sg,c.mul(rg,rg));wgJ=c.mul(c.mul(a.poly(k*z),DJ),c.inv(c.mul(rg,c.sub(rg,a.O))));lgJ=c.mul(c.mul(c.mul(DJ,D0J),a.poly(q)),c.inv(c.mul(c.mul(sg,rg),a.poly(z+1))));assert not c.sub(wgJ,c.mul(a.norm(r*r,s),wg))[0];assert not c.sub(lgJ,c.mul(a.norm(a.o,r),lg))[0]
 AA=a.bound(fmpq_mpoly(source['actual_true_n_leading'],a.C));BB=a.bound(fmpq_mpoly(source['actual_true_n_constant'],a.C));ds=max(int(AA.degrees()[0]),int(BB.degrees()[0]));dr=max(int(AA.degrees()[1]),int(BB.degrees()[1]));assert(ds,dr)==(4,4);unit=a.bound(s**ds*r**dr);a.unit(unit)
 def J(P):return a.bound(a.C.from_dict({(ds-int(m[0]),dr-int(m[1]),int(m[2]),int(m[3]),int(m[4])):v for m,v in P.to_dict().items()}))
 AJ=J(AA);BJ=J(BB);assert J(AJ)==AA and J(BJ)==BB;full=a.bound(a.pmul(AJ,BB)-a.pmul(AA,BJ));S=a.bound(s*s*(s-1)**2*r*(r-1)**3*(s-r)*(s-r*r)*z*(z+1)**2*(q+1));a.unit(S);numeric=a.bound((1-3*k)/8);target=a.pmul(S,numeric);Q,rem=divmod(full-target,c.f);assert not rem;assert a.bound(a.pmul(Q,c.f)+target)==full;assert not c.sub(a.poly(c.red(full)),a.poly(target))[0];assert c.mul(a.poly(numeric),a.poly(-4*(7+3*k)))==a.O
 return finish(a,st,{'actual_J_coordinate_action':'(s,r,q,z,k,n)->(1/s,1/r,q,z,k,n)','actual_J_w_graph':a.encode(wgJ),'actual_J_ell_graph':a.encode(lgJ),'actual_J_q_z_invariance_native_exact':True,'actual_common_known_s_r_unit_clear':str(unit),'actual_reflected_true_n_leading':str(AJ),'actual_reflected_true_n_constant':str(BJ),'actual_positive_cross_full_k2':str(full),'actual_full_k_minpoly_correction':str(Q),'actual_factored_AS_unit_product':str(S),'actual_numeric_AS_unit_factor':str(numeric),'actual_numeric_AS_unit_inverse':'-4*(7+3*k)','all_closed_original_qplus_h_zero_AS_empty':True,'actual_h_is_AS_unit_on_entire_original_general_qplus_AS_domain':True,'actual_h_definition':'h=x0+s*(r+1)/(r*(s²-1))*X+(r²+(2*r+1)*s)/(2*r*(s²-1))*b','actual_global_h_unit_polynomial':'2*r*(s²-1)*x0+2*s*(r+1)*X+(r²+(2*r+1)*s)*b','logical_bridge':'Actual237JpreservesAS/h0, nunchanged; nativeq/zgraphsinvariancegivesreflectedtrueAJ*n+BJnecessitywithpureunitclears^4r^4. AJ*(AA*n+BB)-AA*(AJ*n+BJ)=AJ*BB-AA*BJ=S*(1-3k)/8modf. AllSfactorsexplicitprovedASunits,numericunitinverseexplicitforallconjugates. ContradictiononENTIREh0,notonlyonephaseboundary. Excludeh0thenh(anddisplayedhomogeneouspolynomialunitmultiple)ASunitgloballyonentirecurrentgeneralqplusdomain. NoH/E/Zunitsassertedoutsideh0, noentireqplusASempty/ASsufficiency/fullAS4claim.'})
