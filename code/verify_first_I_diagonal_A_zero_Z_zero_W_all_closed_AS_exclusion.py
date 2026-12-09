#!/usr/bin/env python3
"""Exclude the all-closed proper Z=0,V-unit,W=0 original-AS curve."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_closed_V_Z_curve_sources import Z_zero_source
from first_I_diagonal_A_zero_Z_zero_W_quadratic_all_closed_positive_P import INPUT,ell_source,quartic_source,quartic_finish,W_source,ell_prefix,p_actions,positive
BASE195='certificates/first_I_diagonal_A_zero_rc_plus_one_zero_all_closed_and_shared_square_resultant_curve.json.gz'
BASE196='certificates/first_I_diagonal_A_zero_all_closed_normalized_necessary_curve.json.gz'
CERT='certificates/first_I_diagonal_A_zero_Z_zero_W_quadratic_original_AS_exclusion_all_closed_actual_positive_k8_P.json.gz'
HELPERS=['first_I_diagonal_A_zero_Z_zero_W_quadratic_all_closed_positive_P','first_I_diagonal_A_zero_closed_V_Z_curve_sources','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 for path in [BASE195,BASE196]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 z=Z_zero_source(archive(BASE195));assert json.loads(json.dumps(clean(z)))==archive(BASE196)['fresh_all_closed_Z_zero_rational_parameter_source_and_coprime_quadratics'],'fresh196allclosedZsource mismatch'
 E=ell_source(z);assert E['all_proper_Z0_ell_unit_source_coefficients_exact']and not E['ell_zero_section_is_declared_workingunit'];Q=quartic_source(E);assert Q['status']=='NEEDS_ELL_CHECK';F=quartic_finish(Q);assert F['status']=='ALL_FOUR_J4_CLOSED_W_ZERO_ORIGINAL_AS_EXCLUDED'
 W=W_source(E,Q,F);assert W['status']=='ALL_PROPER_Z0_W_QUADRATIC_SOURCE_NATIVE_PASS';L=ell_prefix(W,E);assert L['status']=='ALL_W_ZERO_V_UNIT_MONIC_ELL1_TWO_COEFFICIENT_VECTORS_NATIVE_PASS'and len(L['records'])==6;A=p_actions(L,W);P=positive(A,archive(INPUT));assert P['all_full_char_zero_positive_k8_actual_P_coefficients_exact']and P['native_max_degrees'][2]==100
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE195,BASE196,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_PROPER_Z_ZERO_V_UNIT_W_QUADRATIC_ZERO_ORIGINAL_AS_EXCLUDED_BY_POSITIVE_K8_ACTUAL_P_COMPLETE',
 'scope':'FirstIdiagonaloriginalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,properC(u-C)unit,Z=0,Vunit,ALLclosedphysicalcoefficients. p=rc=uC,N=n+p,ell=pN-p+1=M*p/tASunit. W=2*(k4-k3-3k2-k+1)*p2+(k4-k3-2k2-3k-1)*p-k4+k3+2k2+3k-1. EntireclosedW0hasNOoriginalASonthisdomain,bothuroots/negativeNak. J4=0,W0allfourclosedrootsASexcludedWITHOUTVunitassumption. WnotdeclaredunitonproperV0. GlobalAS4OPEN.',
 'fresh_all_closed_original_Z_zero_parameter_source':z,
 'fresh_actual_ell_unit_coordinate_15_necessities_and_P_source':E,
 'fresh_W_leading_quartic_all_four_closed_parameter_source':Q,
 'fresh_quartic_ell_linear_solution_and_necessary_unit_residual':F,
 'fresh_W_quadratic_all_necessary_and_P_divisions':W,
 'fresh_derived_all_closed_monic_ell_linear_and_five_necessities_P_prefix':L,
 'fresh_ten_actual_two_coefficient_necessities_true_p_actions':A,
 'fresh_full_char_zero_positive_k8_actual_P_identity':P,
 'logical_bridge':'195wholeA0E=rc+1unit/194tqminusunit/193Mphaseunique/192Kunit/177k0/175n1/179C0retainedallclosed. Fresh196Zsource/globalr=2p2/D,c=D/(2p),D=t(1-p)-2p2k2unit,N=n+p andall15actualNec/Punit+workingunitimagesexactmatches196gold. Newell=pN-p+1=M*p/tunit,N=(ell+p-1)/p mapsall16sourcesandunitnormalizationswithmultiplybacks. RefQ0ell2,barQ0knownunits*W;Wnonunitnotinvertedglobally. OnW0leadingp2coeff2J4:irreducquarticJ4zero handledfirstALLfourconjugates;linearWfixespbyexactfieldinverse,allactualsourcesmappedinell,minpolyquotientmultiplybacks,ellunitpowersremoved. Actualrefbecomeselllinear,LCfieldunitandellimageexplicit;oneotherNecresidualhasnativeinversemodJ4,soALLfourW0J40ASempty,independentVunit. ThusJ4ASunitONW0only. Fullpquadraticlongdivisionall15Nec/P,allquotients/fractionmultiplybacksandONLYknownASunitcontents=>pdegree<=1/refell1afterellunitdivision. OnVZunit,preWactualell2LCisphysicalworkingunit. ExactWcongruenceLCpre*(unitScale*ell)=LCderived provesnewell1LCASunitatALLclosedW0;unitScale*ellcontainsnoellandonlyknownunits. NoforeignpureκLCnorminverted. Monicell1necessityreducesONLYfixedlowprefixfiveNecindices1/11/2/5/6plusactualP15toell0,pdegree<=1,allpositivequotients/fullmultiplybacks/derivedworkingden;validprefixstopsbeforeunneededrow7cap101. EachNecandtruepactionreducedmodWbeforeunitnormalization=>tennecessaryvectorsbasis(1,p),actualPunitvector. FixedtenpolynomialκweightsFULLQQ[ell,p,k]identity sumwiVi=k8*TactualPunit,allpolynomialcoeffsreplayedatmaxκ100EXACT/592bits. κunit177=>contradictionALLclosedproperZ0VunitW0. Noassumedgenericκ/p/ellroot or unhandledκpole. Bothuroots andnegativeNak retained.',
 'retained_verification_scope':'Fresh196Zsource/from195actualNecandPbridgeequalsoldgold,allphysicalunitmaps;newellmap/J4allclosedsource+inverse-residual/Wquotients/derivedLCunit/monicellprefix/truepactions/positiveκ8Pallfullnativechar0. RetainedoldwholeA0gates/originalQ-PphasebridgeandCendpointsbyfixedarchives/allpinnedhashes,notoldwholeexecutions. Fp1009rank136202x166/Dixononlydiscovery,actualproofindependentliteralweights. PositivePopov79.452s/2379nativeproducts/maxκ96/3683bitswasaseparatevaliddiscovery,notneededbythisproof.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms. AllWquadraticmaps1881products/maxell,p,k4,18,92/67bits. Fixedellprefixmaxκ93/74bits,truepactions75products/maxκ96/76bits,positive11products/maxκ100EXACT/592bits. Wholeellmoduleunneededrow7nativecap101STOPpreserved,nocapextension;onlyindependentlyreplayedminimalfiveNec/Pprefixneededforproof.',
 'remaining':'ProperZ0VunitW0ASemptyCOMPLETE,J4fourclosedW0ASemptyCOMPLETE. RemainingproperZ0ASisV0finite484201orVWunit;newWunitmaypermitell-adiclinearregularization/referenceell2retained. EntireC=uASfinite15480203,properopenVZ/otherparents/Omega/boundaries/forms/globalAS4OPEN.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ALL_CLOSED_PROPER_Z0_V_UNIT_W0_ORIGINAL_AS_K8_P_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'properZ0VunitW0allclosedκ8Pexclusion certificate mismatch'
