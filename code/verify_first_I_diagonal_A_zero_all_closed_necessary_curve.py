#!/usr/bin/env python3
"""The entire normalized original-AS necessary locus on the A0 parent chart is a curve."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_closed_V_Z_curve_sources import Z_zero_source,V_zero_source
BASE='certificates/first_I_diagonal_A_zero_rc_plus_one_zero_all_closed_and_shared_square_resultant_curve.json.gz'
CUDIM='certificates/first_I_diagonal_C_equals_u_generic_support_and_closed_V_finite_bound_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_all_closed_normalized_necessary_curve.json.gz'
HELPERS=['first_I_diagonal_A_zero_closed_V_Z_curve_sources','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE)
 for path in(BASE,CUDIM,C0):
  for name,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 z=Z_zero_source(base);v=V_zero_source(base)
 assert z['actual_two_quadratic_gcd_text']=='1'and z['all_char_zero_coprimeness_exact']and v['actual_gcd_first_two_text']=='1'and v['all_V_zero_and_physical_n_boundary_M_K_E_images_exact']
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE,CUDIM,C0]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_ENTIRE_A_ZERO_ORIGINAL_AS_NORMALIZED_NECESSARY_LOCUS_DIMENSION_AT_MOST_ONE_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC/allclosedcoefficientvalues. NormalizednecessaryASlocusdimension<=1,includingallV0/Z0/openVZ andC=u/C0gates;bothuroots andnegativeNakconjugation. Classification,ASsufficiency,fullisomorphisms/globalAS4NOTcomplete.',
 'fresh_all_closed_Z_zero_rational_parameter_source_and_coprime_quadratics':z,'fresh_all_closed_V_zero_shifted_parameter_source_and_coprime_necessities':v,
 'logical_bridge':'195wholeA0E=uC+1 unit;194t/qminus,193M,192K unit,177k0/n1175 andC0179 retainedgates. Proper195openV*Zunitnormalizednecessarylocusdim<=1bytwocoprimeresultantcofactors+monicn3. NewZ0: p=rc unit,E=p+1unit,D=t(1-p)-2p2k2=2pcunit;globalinverseparamr=2p2/D,c=D/(2p),N=n+p. FullZzero/p/M identities M=t(pN-p+1)/p;allphysicaln-boundary/r+-/c-1/K/M units factorizedandmultiplyback. p-1andNNEVERinverted. FullactualH3/newlinearnecessities/actualPtargetmappedwithknownunitnormalizations. TwoactualNquadraticpolys158/225termsgcd1 QQ[N,p,k];3variableUFDcommonzeroheight>=2=>dim<=1underanychar0fieldextension. Finiteuroots/phaseuniqueness/globalr-cparampreservedimension. AlsoNlinearS-paironlyremovesphysicalworkingunitG=p2*Kz/2,notforeignF13,soallcoefficientvaluesincluded. NewV0: A=(k2-1)(k3-k2+3k-1),B=k6+k5+4k4+4k3+3k2-k,gcdA_B1=>AunitONV0only. NaturalN=n+r*c BEFOREr=B/A,fullforward/inversepolynomialshiftandallrsyntheticdivisionquotientmultiplybacks. Workingunitfactorizationspreservephysicaln=(AN-Bc)/A andn+-1/n-3,Mnum/A,Knum/A,E=(Bc+A)/A,r/r+-1,c/c-1. A oritscubicfactorNOTassumedunitoutsideV0. Fouractualnecessities/Punitmapnativelywithinbounds;H3image151termsdegree(N,c,k)2,3,25andE2image268terms3,4,29havegcd1 QQ[N,c,k],hencecommonzeroheight>=2/dim<=1ALLclosedV0,includingZ0andanyleadingdrops. Bothuroots anduniquephasepreserved. FiniteunionproperopenVZ/Z0/V0thereforedim<=1. RetainedC=u190dim<=1andC0179emptyglueENTIREA0physicalchart,negativeNakbyGaussianconjugation. No finite-point dimension proof or assumedgenericfinitenessatclosedfibers.',
 'retained_verification_scope':'195actualoriginalnecessities/actualPunitbridge/openVZcurve/E0ASexclusion and190Cudim/179C0empty retainedliteral/allpinnedhashes,notoldwholeexecutions. FreshallclosedZ0physicalunitfactorizations/globalr-c-Nmaps/actualQ-Ppullbacks/twoquadgcd/Nlinearpositivepseudopair;freshV0A_Bgcd/fullNandinverseshift/allsyntheticmultiplybacks/allphysicalunitimagesandfactorizations/fourQ-Ppullbacks/twonecessitygcd. Exactchar0polynomials,nofinitepoints.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachparameterdegree100/40000bits/100kterms. Z0source371products/maxN,p,k5,19,32/33bitsbeforeextrapseudopairchecks. V0phase36products/maxN,r,c,k4,9,4,14/16bits,coefficientmap300products/maxN,c,k4,4,56/38bitsbeforeextraphysicalmapchecks. AdditionalF13conditionalmonicquadWIP511products/maxp,k29,78/70bitsnotneededforALLclosedcurvebound;F13NOTdeclaredglobalunit. Boundedmatrixcandidatefailuresnotnonmembershipproofs.',
 'remaining':'EntireA0normalizednecessaryASlocusdim<=1,notASclassified. ActualclosedV0/Z0Q/Psystemsnowexplicit;nextproveactualPpositiveidentityorrecognizeallAScurveswithallcoefficients/isomorphisms. Z0Nlinearandtwoquadratics, V0N2/N3andP512termsareboundedreadytargets. OpenproperVZcurve andC=uVunitDelta0curvealsoOPEN;otherparent/Omega/projectiveboundary/forms/globalAS4OPEN.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_ENTIRE_A_ZERO_NORMALIZED_NECESSARY_CURVE',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entireA0allclosednecessarycurve certificate mismatch'
