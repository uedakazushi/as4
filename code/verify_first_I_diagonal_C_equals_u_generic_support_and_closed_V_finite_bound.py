#!/usr/bin/env python3
"""Explicit generic AS exclusion, dimension <=1, finite closed-V candidates.

Delta and the degree-262-bounded resultant are defined by determinant
indices, not expanded.  Their nonzero fixtures are computed exactly.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors import run as parameter
from first_I_diagonal_A_zero_C_equals_u_three_row_parameter_support import run as support
BASE='certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz'
M0='certificates/first_I_diagonal_C_equals_u_M_zero_original_AS_exclusion_all_closed.json.gz'
T0='certificates/first_I_diagonal_C_equals_u_k_square_plus_one_zero_original_AS_exclusion_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_equals_u_leading_cubic_zero_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_generic_support_and_closed_V_finite_bound_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors','first_I_diagonal_A_zero_C_equals_u_three_row_parameter_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE)
 for path in(BASE,M0,T0,C0):
  for name,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 (ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json').write_text(json.dumps(base['fresh_essential_quadratic_algebra_and_module'],indent=2)+'\n');p=parameter();s=support(fresh=p);o=s['fresh_open_V_actual_three_row_support'];c=s['fresh_closed_V_actual_finite_resultant_support'];assert o['all_actual_cubic_quotient_and_unit_normalization_coefficients_exact']and o['actual_nonzero_point_determinant']=='-1120973741074936053626503605113585664000000';assert c['all_synthetic_division_content_and_primitivity_coefficients_exact']and c['actual_n_degrees']==[2,5]and c['actual_k_degrees']==[32,51]and c['actual_resultant_degree_upper_bound']==262;assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE,M0,T0,C0,'code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_WORKING_C_EQUALS_U_EXPLICIT_GENERIC_AS_EXCLUSION_NORMALIZED_DIMENSION_AT_MOST_ONE_AND_FINITE_CLOSED_V_CANDIDATE_BOUND_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1C=u. AfterretainedclosedgatesM/t/candK/J/H/L/n1/k0,normalizedparameter-projectivephaseASlocusiscontainedinexplicitnecessarylocusdimension<=1. OnV0atmost1048normalized(n,u,k,projectivephase)geometriccandidatesperscalarNakSign;not1048ASalgebrasorgradedisomorphismclasses.','fresh_parameter_only_norm_and_minors':p,'fresh_generic_and_closed_V_support_source':s,'logical_bridge':'Retained184finitephasecoverandactualoriginalQ/Pcoordinates,185M0=>Munit=>smalllinearfixedz,186t0=>t=k2+1unit,188c0=>A=(k2-1)cunit. FreshnormN(n,r,k)degree3inn,leadingr2*t2*V/4,V=A*r-B. OnVunitmonicN,actualpositiveparameterrows13/12/8dividedwithfullall-coefficientquotientmultiplybacks;workingunitnormalize3remaindersR_i0+R_i1*n+R_i2*n2. ThusASimpliesW(r,k)*(1,n,n2)^t=0. Delta=detW(indexdefinition,notexpanded)mustzero;DeltaunitopenASexcluded. Exactfixture(r,k)=(2,2)liesincoefficientworkingringandDelta=-1120973741074936053626503605113585664000000nonzero,soDeltaisnonzeroandthisopenisnonempty. Delta0in2dim(r,k)basehasdimension<=1;monicn3finitecoveranduniquelyfixedphase/allurootsfinite=>normalizednecessarylocusdim<=1onVunit. OnV0,Aunitgivesr=B/A. ActualnormNandminor13syntheticrdivisionwithallmultiplybacks;coefficientcontentsareworkingunitsverifiedbyfactorizationsofderivedA/B/B+-A/Knum/Jnum/Hnum. PrimitiveH_N(n,k),H_Q(n,k)have n-degree2/5,k-degree32/51. ActualpositiveBezoutofthreeH_Ncoefficientpolynomialsis1,soH_Nneveridenticallyzeroforanyk;atmost2nrootseachk. ResultantR(k)=Res_n(H_N,H_Q)definedunexpanded7x7Sylvester,degree<=5*32+2*51=262. Exactk2SylvesterGaussianeliminationgivesnonzerodeterminant,soRisnonzero. ASonV0impliesR(k)=0,henceatmost262kvaluesand524(n,r,k)points. Bothurootsanduniquephase=>atmost1048normalizedparameter/projectivephasepoints. NoneassertedASsufficient. ClosedVfinitealsodim0,soallremainingC=unormalizedASnecessarylocusdim<=1.','retained_verification_scope':'184actualoriginalsourcesand185/186/188allclosedASexclusionsretainedliteralcertificates/allhashes,notfresh50s/4s/4s/10swholeexecutions. Newparameternorm/minors,cubicquotientmultiplybacks,threeactualremainderrows,pointdeterminant,closedVsyntheticdivisions,unitfactorizations/coefficientcontents,coefficientBezout,andk2Sylvesterfullscalararithmeticfreshnative. Humanproofuseslinearalgebra,finitecoverdimension,andresultantdegreebound;noexpandedDelta/Rcoefficientreplayclaim.','resource_controls':'120smeaningfulstage/600swhole/2GiB;nativeeach1mproducts/eachparameterdegree100/40000bits/100kterms. Matrixfixture49cells,farbelow2m. SymbolicDeltaandresultantleftasindexeddefinitions,notexpandedpolynomialsabovebudget. Thisprovesactualexplicitgenericexclusionandfinitebound,notcompletionofremainingASrecognition. No capsraised/expectedgoldoverwritten.','remaining':'ClosedV0finitecandidateexclusion/recognitionOPEN;degree<=262resultantnotexpandedorfactored,rootsnotenumerated. OnVunitactualDelta0curveASrecognition/exclusionOPEN. OtherA0parents/Omega/projectiveboundaries/otherforms/globalAS4OPEN. NextuseclosedV0MacaulaycoefficientmoduleoverQQ[k]toobtainboundedpositiveworkingunitidentityorfinitepolynomialannihilator,notrepeatfailedQQ(k)Euclideanexpandedweights.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_WORKING_C_EQUALS_U_GENERIC_SUPPORT_AND_FINITE_CLOSED_V_BOUND',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=u generic support/finite closedV bound certificate mismatch'
