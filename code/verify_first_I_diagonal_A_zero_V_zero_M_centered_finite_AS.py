#!/usr/bin/env python3
"""All-closed V-zero original-AS candidates are finite, with a normalized bound of 588."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Z_quadratic_and_uniform_parent_fibers import compute as compute199
from first_I_diagonal_A_zero_V_zero_M_centered_finite_AS_source import INPUT,replay_prefix,F8_closed_source,F8_positive,M_centered_sources,shared_cubic_elimination,second_c_elimination,linear_M_resultant,rational_map_and_finite_bound
BASE='certificates/first_I_diagonal_A_zero_Z_zero_all_closed_quadratic_and_entire_parent_uniform_finite_fibers.json.gz'
CERT='certificates/first_I_diagonal_A_zero_V_zero_M_centered_all_closed_finite_AS_bound_588.json.gz'
HELPERS=['first_I_diagonal_A_zero_V_zero_M_centered_finite_AS_source','verify_first_I_diagonal_A_zero_Z_quadratic_and_uniform_parent_fibers','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));retained=archive(BASE)
 for name,h in retained['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 fresh199=compute199();assert fresh199==retained;fresh197=fresh199['fresh_entire_revision198_positive_monic_N2_and_197_replay']['fresh_entire_revision197_source_closed_poles_and_positive_monic_frames'];fixed=archive(INPUT)
 prefix=replay_prefix(fresh197,fixed['circuit']);assert len(prefix['nodes'])==117 and prefix['all_117_prefix_nodes_and_both_necessary_targets_exact']
 closed=F8_closed_source(fresh197['fresh_actual_P_unit_reduction_to_377_term_N_cubic']);positive=F8_positive(closed,fixed);assert positive['all_char_zero_positive_P_coefficients_exact']and positive['target_D_power']==0
 centered=M_centered_sources(prefix,fresh197);shared=shared_cubic_elimination(centered);second=second_c_elimination(shared);param=linear_M_resultant(shared);finite=rational_map_and_finite_bound(second,param,centered)
 assert finite['all_rational_c_M_maps_and_exact_nonzero_witness_verified']and finite['unexpanded_eta_numerator_degree_bound']==242 and finite['exceptional_Q_root_bound']==26 and finite['normalized_AS_candidate_bound_both_u_per_Nak_sign']==588
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_ENTIRE_A_ZERO_V_ZERO_ORIGINAL_AS_FINITE_NORMALIZED_CANDIDATE_BOUND_588_COMPLETE',
 'scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,V0,ALLC/allclosedcoefficientvalues. ClosedF8all8rootsASexcluded. RemainingproperV0AShascuniquelyrationalink;outsideQ6*Q20rootsm/nuniquelyrationalinkandk liesinzerosofnonzeroUNEXPANDEDeta degree<=242. Q6/Q20exceptional26κhave<=2Nrootsby198. Thus<=268κand<=588normalizedphysicalAScandidatesincludingbothurootsperNaksign;CuV0empty191/C0empty179gluewholeA0V0. NOTisoclasses/ASexistence/fullrecognitionorallASexclusion/globalAS4completion.',
 'fresh_entire_revision199_quadratic_patches_and_uniform_fibers_replay':fresh199,
 'fresh_117_node_positive_N2_and_Nlinear_prefix':prefix,
 'fresh_F8_closed_all_eight_original_Q_P_source':closed,'fresh_F8_all_eight_positive_actual_P_identity':positive,
 'fresh_physical_M_unit_centered_four_necessary_sources':centered,
 'fresh_shared_c_cubic_positive_elimination_and_M_unit_division':shared,
 'fresh_c_quadratic_positive_pseudo_elimination':second,
 'fresh_two_m_linear_positive_parameter_resultant':param,
 'fresh_rational_c_m_AS_maps_and_unexpanded_eta_nonzero_degree_bound':finite,
 'logical_bridge':'Full199freshreplaymatchesfixedgold. Extend113prefixby4necessarynodesL172=>117allcoeffnative. OnV0A/Bphysicalunits, t=k2+1,U=(A+B*k2)/t polynomial, m=A*N+2U*c andphysicalM=t*m/Aidentitychecked=>mASunit. FullfourH2/L172/Q0/Q1mapsviaN=(m-2U*c)/A withallrationalcoeff/unitmultiplybacks. Q0c3LCcommonU6nonunit: twoLCratioscancelU6algebraically,FINALdenphysicalqminus/G4only. SubtractratioQ0,allc3cancelandnumeratorsEXACTm-multiples;dividephysicalm=>two mlinear/c2necessities. Theirc2positiveS-pairandmlinearresultant/removeONLYknownASunitsgiveF8*H(m,c,k)andF8*R(c,k),bilinearm/candlinearc. NativeclosedF8irreducible8source/minpolyallmultiplybacks+15literalweightsactualPpositivepower0=>ALL8ASexcluded,noforeignpoles. ThusF8unit,R=0,H=mJ(c,k)+cQ(k)=0. gcdR0_R1=1univκ=>R1cannotzeroatAS,Rforcesc=-R0/R1degree32/33. QnonphysicalzerosONLYirreducibles6/20(deg26total),physicalfactorsalreadyunits. Qunitbranch:physicalm/cunitsforceJnonzero,hencem=-Qc/Juniquerationalκdegree62/58;fullmapidentitiesnative. ComposeactualQ0withtheseimagesFORMALLY,clear mDen^2*cDen^3: unexpandedeta numerator degree<=242 calculatedfromEACHliteralQ0monomial. Exactκ2 rationalmapsdennonzeroandactualQ0valueNONZERO194bits=>eta notidenticallyzero. Standardpolynomialrootboundgives<=242κonQunitbranch/unique c,m/n. Qzero26κstilluniquec;198globalmonicN2gives<=2Nroots. Bothuroots/uniquephase=>2*(242+2*26)=588normalizedcandidatesperNaksign. 191CuV0empty/179C0emptyglueALLC. NegativeNakGaussianconjugate.',
 'retained_verification_scope':'Entire199/198/197freshreplaysandfixedgoldchecks;new117prefixandallMcentered/sharedc3/mdivision/resultant/rationalmapcoefficients/closedF8positivePidentity. Exactnonzeroone-pointwitnessONLYprovesdefinedeta polynomialnonzero;allclosedconclusionsfollowfullsymbolicmaps+degree/rootargument. eta242coefficientsNOTexpanded/replayed;nohighdegreecandidateweightsadopted. Endpoints/phaseuniquenessretainedthrough199proof/pinhashes,notoldwholeexecutions.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachACTUALpolynomialparameterdegree100/40000bits/100kterms. Allnewnativepolynomials/productsbounded;prefixmaxκ88/6034bitsretained. F8positive30products/maxN,c,k7,8,14/935bits. Msource54products/max3,4,53/2542bitsbeforephysicalMcheck;shared28products/max58;second6products/max80;linearresultant11products/max86;maps28products/max69/2555bits. Analyticdegreebound242isunexpandedordinaryrationalcomposition,notaclaimofnative242-degreepolynomialidentityorcapextension. GenericκBuchbergerSTOP112/expandedweights144,188,180NOTproof. Initialpureκ34guessfailedandNOTused.',
 'remaining':'AllA0V0ASfinite<=588butcandidateASrecognition/exclusion/isomorphismOPEN. ActualQ1Mzero-sectionpositivequotient/subtract/mdivision15products/max39/24bitsnewWIPready;additionalM-saturatedsourcecouldgiveboundedunitcertificateandremove588. ProperZ0Vunit/openproperVZ/CuVunitDelta0/otherparents/forms/globalAS4OPEN.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_ENTIRE_A_ZERO_V_ZERO_FINITE_AS_BOUND_588',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'allclosedV0finiteAS588 certificate mismatch'
