#!/usr/bin/env python3
"""Fifty closed V-zero AS exclusions, unique rational parameters and an actual c/k Pfaffian unit."""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_V_zero_M_centered_finite_AS import compute as compute200
from first_I_diagonal_A_zero_V_zero_M_adic_all_closed_fields_and_parameter_P import INPUT,closed_source,positive,all_M_sources,regularize_M_zero_sections,direct_monic_and_P_linear,remove_P_c_quartic,P_parameter_unit
BASE='certificates/first_I_diagonal_A_zero_V_zero_M_centered_all_closed_finite_AS_bound_588.json.gz'
CERT='certificates/first_I_diagonal_A_zero_V_zero_50_closed_AS_exclusions_M_adic_actual_parameter_P_unit_and_finite_484.json.gz'
HELPERS=['first_I_diagonal_A_zero_V_zero_M_adic_all_closed_fields_and_parameter_P','verify_first_I_diagonal_A_zero_V_zero_M_centered_finite_AS','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));retained=archive(BASE)
 for name,h in retained['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 fresh200=compute200();assert fresh200==retained;fresh197=fresh200['fresh_entire_revision199_quadratic_patches_and_uniform_fibers_replay']['fresh_entire_revision198_positive_monic_N2_and_197_replay']['fresh_entire_revision197_source_closed_poles_and_positive_monic_frames'];fixed=archive(INPUT);closures={};ctx=fmpq_mpoly_ctx.get(('k',));qs=[]
 for tag,case in fixed['cases'].items():
  q=fmpq_mpoly(case['minpoly_text'],ctx);assert q.degrees()[0]==case['degree'];assert all(q.gcd(p).is_constant()for p in qs);qs.append(q)
  source=closed_source(fresh197['fresh_actual_P_unit_reduction_to_377_term_N_cubic'],case);rp=positive(tag,source,case);assert source['all_source_minpoly_and_physical_maps_exact']and rp['all_char_zero_positive_P_coefficients_exact']and rp['target_D_power']==0;closures[tag]={'fresh_closed_original_Q_P_source':source,'fresh_positive_actual_P_identity':rp}
 assert sum(case['degree']for case in fixed['cases'].values())==50
 mapped=all_M_sources(fresh197);regularized=regularize_M_zero_sections(mapped);direct=direct_monic_and_P_linear(mapped,regularized);lower=remove_P_c_quartic(mapped,direct,fixed['cases']['F18']);finite200=fresh200['fresh_rational_c_m_AS_maps_and_unexpanded_eta_nonzero_degree_bound'];parameter=P_parameter_unit(mapped,finite200,lower,fixed['cases'])
 assert mapped['target_is_physical_M_unit']and regularized['status']=='ALL_SELECTED_Q_P_ZERO_SECTION_REGULARIZATIONS_EXACT'and direct['all_direct_monic_N2_positive_and_regularized_P_linear_coefficients_exact']and lower['all_P_minus_necessary_c_quartic_and_unit_coefficients_exact']and parameter['all_P_parameter_unit_positive_elimination_and_unit_multiplybacks_exact']
 assert finite200['unexpanded_eta_numerator_degree_bound']==242;bound=2*finite200['unexpanded_eta_numerator_degree_bound'];assert bound==484
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_V_ZERO_FIFTY_ADDITIONAL_AS_EXCLUSIONS_ACTUAL_PARAMETER_P_UNIT_AND_FINITE_484_COMPLETE',
 'scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,V0,ALLC/allclosed. Fourirreduciblefieldsdegrees6/18/6/20ALL50distinctclosedκvaluesASexcluded. Q6/Q20oldexceptionsgone=>allremainingproperV0ASc/m/nuniquerationalκ;eta242nonzero200=>κ<=242and<=484normalizedphysicalcandidatesbothurootsperNaksign,notisoclasses/ASexistence. FullASexclusion/recognition/globalAS4OPEN.',
 'fresh_entire_revision200_finite_AS_replay':fresh200,
 'fresh_all_four_closed_field_original_Q_P_sources_and_positive_identities':closures,
 'fresh_all_actual_M_coordinate_15_Q_and_actual_P_sources':mapped,
 'fresh_global_M_zero_section_positive_Q_P_regularizations':regularized,
 'fresh_direct_positive_monic_M_quadratic_and_actual_P_linear_reduction':direct,
 'fresh_F18_unit_necessary_c_quartic_and_actual_P_lower_c':lower,
 'fresh_actual_c_k_parameter_P_unit_positive_elimination':parameter,
 'all_closed_field_root_count':50,'remaining_normalized_AS_candidate_bound_both_u_per_Nak_sign':bound,
 'logical_bridge':'Fresh200wholefixedgoldreplayretainsalloriginalsource/gates/Munit117circuit/R-Hrationalmap/eta242nonzeroandendpoints. NewU6monicdegree6,F18degree18,Q6degree6,Q20degree20irreduciblefields,pairwisecoprime,allphysicalr/n/M/E/maps/minpolyquotientmultiplybacks;each15literalpolynomialweightsdegreeκ<fielddegreeexpressactualPunitinactualnecessities,power0/noforeignpoles. Henceall50κvaluesASexcludedONV0only. OldQκnonphysicalfactorsONLYQ6/Q20nowunits;H=mJ+cQnecessityandm/cunits=>JASunitgloballyremainingV0. Thus200c/m/nmapsuniqueeveryremainingκ,nounhandled26branch;eta242nonzero=>242κ,2uroots/uniquephase=>484candidates;CuV0empty/C0emptyglueALLC. FreshALL15Q+actualH377PtargetmappedtoMcoordinatewithknownunitnormalizations. For12selectedsources/target,formalM0-sectiondivisioninQQκ[c]isdiscoveryonly;clearALLcoefficientdenominatorsandsubtractactualQ0togiveglobalpositiveidentities. Exactm-factorremovedONLYwhenfullM0remainderzero;otherwisekeepremainder/nonewMdivision. FinalPmultiplierden k*qminus*U6isASunitbynewU6exclusion;allactualPunit implicationspreserved. NoassumptionunitU6outsideV0. ActualQ0andfirstregularizedQ1m2LCpairc-linear,pureκBezoutδhasphysicalfactors+D3only=>directmonicm2checked. ReducregularizedQ1andPtomlinearfullcoeff. Q1linearhasF18factor;newF18gateallowsdivisionanditsc4LConlyphysical/F18units,subtractnecessarytoactualPunit=>mlinear/c3/κ41. MultiplybyderivedJASunitandsubtractP_m*actualHnecessary=>actualparameterPunitc4κ68withpureκworkingunitden8. Allpositivecoefficients/workingunits/fullmultiplybacksreplayed. ASnecessaryonly,noequivalenceorASsufficiencyclaim.',
 'retained_verification_scope':'Entire200freshreplaymatchesfixedgold;new50closedrootsallcharzeroidentities,fullMmap/sourceunitbridges,12Msectionregularizations,directmonicm2,actualPlinear/cquartic/parameterunit. Eta242nonzeroand588argumentretained200analyticproofnowwith26exceptionalκempty;etaNOTexpanded. Oldglobalwholevalidationcommandsnotrerununiformly.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms. Closedpositiveeach30products;U6max7,8,10/645bits,F18max7,9,34/2467bits,Q6max7,9,10/979bits,Q20max7,9,38/3644bits. ALLselectedMsectionoperationsmax95/57bits;directmonic/Plinear38products/max69/43bits;Pquartic18products/max69;Pparameter19products/max74/2558bits. StoppedhighQ7fullMlinearreduction115notused;all12Msectionregularizationscompleteindependently. ParametercoefficientAnsatzprofilesP_c7/P_c9/unit1_c9nocandidateNOTnonmembership,no capraised.',
 'remaining':'ClosedV0actualASexclusion/recognitionstillOPEN,<=484candidates,allparentparametersuniqueperκ. ActualparameterR(c,k),necessaryresultantpolysc5κ84/73/69/68andactualPunitc4κ68nowready. Boundedκcoefficientmatrixprofilesnocandidate,notnonmembership. NewalternativeCuMunitcoordinate/source/reductionneedsnativeprobe;Z0Vunit/openproperVZ/CuopenDelta/otherforms/globalAS4OPEN.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_V_ZERO_50_EXCLUSIONS_PARAMETER_P_UNIT_FINITE_484',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'V0fiftyclosedASexclusions/parameterPunit/484 certificate mismatch'
