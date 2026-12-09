#!/usr/bin/env python3
"""Fixed proper parent AS support via three positive rows and a formal minor."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_parent_n_r_inverse_unit import compute as compute248
from first_I_diagonal_qplus_closed_H_formal_parent_minor_source import INPUT,BASE248,BASE247,BASE246,BASE245,BASE244,matched_adopted_ancestors,original_J_invariant_phase_basis,genuine_mR_parent_chart,selected_original_cover_quadratics,selected_J_even_odd_descent,three_literal_positive_parent_rows,exact_parent_fibre_of_formal_minor,original_unit_Y_reference_for_phase_uniqueness
CERT='certificates/first_I_diagonal_qplus_closed_H_actual_J_mR_Cayley_six_original_three_positive_rows_formal_nonzero_parent_minor_all_AS_support_rank_two_unique_phase.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_formal_parent_minor','first_I_diagonal_qplus_closed_H_formal_parent_minor_source','verify_first_I_diagonal_qplus_closed_H_parent_n_r_inverse_unit','first_I_diagonal_qplus_closed_H_parent_n_r_inverse_unit','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute248();assert previous==archive(BASE248),'fresh248 WHOLE differs from adopted closed parent mR unit'
    chain=matched_adopted_ancestors(previous);fixed=archive(INPUT);basis=original_J_invariant_phase_basis();chart=genuine_mR_parent_chart();source=selected_original_cover_quadratics(chart,fixed['actual_selected_original_owners']);descent=selected_J_even_odd_descent(chart,basis,source);positive=three_literal_positive_parent_rows(chart,descent,fixed);point=exact_parent_fibre_of_formal_minor(chart,positive,fixed);yref=original_unit_Y_reference_for_phase_uniqueness()
    assert positive['actual_all27_positive_phase_backmaps_exact'];assert time.monotonic()-st<600;signal.alarm(0)
    pins=[BASE248,BASE247,BASE246,BASE245,BASE244,INPUT]+['code/'+name+'.py'for name in HELPERS]
    out={'status':'GENERAL_QPLUS_CLOSED_H_GENUINE_ACTUAL_J_MR_CAYLEY_SIX_ORIGINAL_THREE_POSITIVE_ROWS_FORMAL_NONZERO_PARENT_MINOR_ALL_AS_SUPPORT_PROPER_CLOSED_AND_RANK_TWO_UNIQUE_NORMALIZED_PHASE_COMPLETE',
      'scope':'OriginalFirstIdiagonalmainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1,closedPARENTH0. ParentASunitsr±1andmRfrom233/247/248. Genuinerho=(r-1)/(r+1),x=((s-1)/(s+1))*rho,y=rho²,m=n-1-r-1/r. ActualgeneratorJrho->-rho,m/x/y/kfixed; actualrhoASparentrootnotκstoragealias. ASparentmustlieinnonzeroFORMALdet3(A)=0;notwholeH0ASempty/notASsufficiency/notglobalAS4classification.',
      'fresh248_whole_closed_parent_n_r_inverse_AS_empty_global_mR_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
      'fresh_matched_adopted_ancestor_chain':chain,
      'fresh_original_H_zero_actual_J_invariant_affine_phase_basis_and_all_two_way_coefficients':basis,
      'fresh_genuine_actual_J_mR_Cayley_parent_chart_two_way_graphs':chart,
      'fresh_selected_six_original_Cayley_quadratic_positive_source':source,
      'fresh_selected_six_actual_J_even_odd_twelve_quadratic_positive_descent':descent,
      'fresh_three_literal_positive_parent_rows_all27_original_phase_backmaps':positive,
      'fresh_exact_allowed_parent_fibre_proving_formal_minor_nonzero_each_k_branch':point,
      'fresh_original_unit_Y_reference_for_rank_two_phase_uniqueness':yref,
      'mathematical_formal_minor_lemma':'LetU1/U2/U6betheprovedparentunitcolumnscalesforthreephysicalmonomialsB/B²/TB. AtEVERYoriginalASpoint,theverifiedpositiveequationssayA*(U1*B,U2*B²,U6*T*B)=0. U1*BASunit. Formaladjugateidentityoveranycommutativeringgivesdet(A)=0. Overeachresiduefieldcolumn0isacombinationoflast2columns,sorankA=rankA_last2<=2. Rank2last2columnschartsuseordinary2x2CramerandUratios tofixB/T; b=(s+1)B,X=r(T+s-1/s)/2-b/2,andtheverifiedoriginalunitYreferencefixesY. Noinverseofunknownminoronitsclosedpart; ranklast2<=1impliesall2x2minorsofAzeroatASpoints. Theseareuniversalalgebrallemmasappliedtothefullyverifiedpositiveequations,notextrapolationfromafinitepoint.',
      'formal_minor_definition_and_nonexpansion':'Aistheliteral3x3polynomialmatrixinthepositive-sourcepayloadoverQQ[m,x,y,k]/(k²+2k-1),withnoothercoefficientvariable. DefineDeltaastheordinary3x3determinantofA. ItisNOTanexpandednativepolynomialcertificateorastoragealias. Allactualcomputedentry/referenceproductskeepphysicalmonomialcaps. Theexactallowedparentpointm4/x3/y5givesnonzeronumericκnorm,soevaluationprovesDeltaNOTzerooneachκbranch. ConsequentlytheASsupportiscontainedintheproperclosedDelta0partofthisparentunitopenanditscomplementisASempty. NoallclosedH0exclusionclaimed.',
      'dimension_corollary':'Thenecessaryphasechart246hasfinitefibreslength<=5atfixedactualparent. Genuinerho²=yandu²=sarealgebraicparentextensions,andotheroriginalparentcoordinatesarerationalgraphs. OnthenecessarychartwithDelta0allirreduciblecomponentshavetranscendencedegree<=2overeachκbranch: theirgenericphasefieldisalgebraicovertheactualparentfield,whichisalgebraicoverthethreeparentbasefieldwithnonzeroDelta. ThisisadimensionboundforthenormalizednecessaryparameterchartcontainingallcurrentH0ASpoints,notsufficiency/moduli-isomorphismclassification.',
      'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariables100/40000bit/100ktermsincludingALLphase/referencecoefficientrowsANDsourceweights/2Mconstantcells. Originaln/s/r/ell/kcontextkeeps2ds+dr+dell<=100anddr+dell<=100. Genuinecovercontextm/x/rho/w/kkeeps4dm+3dx+drho+2dw<=100; descendedm/x/y/w/kkeeps4dm+3dx+2dy+2dw<=100. κalwaysoriginalactualk,funchanged;rhoisgenuineactualJparentrootandbothrootbranchesretained. Exactlysixoriginalowners0/1/2/3/4/7andthreepositiveweightsrows,notunneededfull22rowGauss. All27FULLκ²referencebackmapswithknownparentunitdenominators. WholeformalminorNOTexpanded;formerlyexpandedcofactorsover-degreefailuresretainedNOTPASS. Standardformalranklemma+exactnonzerofibreisaDIFFERENTstructuralsupportprooftarget,notexpandedASunitidentityorcapextension. Four-rowattemptfailed100k;threerowswitnesshas71694reference+19597basicinputtermsbeforeaddingboundedunitscales. OriginalYunitreferenceprovesphaseuniquenesswithoutfourthWrow. Fixednosolver/GF/CRT/RR/CAS. UnknownκdependentASunitconjugateNormneverassumedunit. ExactfibreprovesNONZEROpolynomialonly;allclosedASnecessitycomesfrompositiverowsanduniversaladjugatelemma.',
      'remaining':'ProperclosedDelta0parentASsupportremainsunclassified. Last2columnrank2openhasnecessaryrationalphaseCramergraphs,butfulloriginalQ/Pf,ASexistence/sufficiencyandrecognition/isomorphismsremain. Last2columnrank<=1closedrequiresrankA<=1andfurtheroriginalequations. Closedr²+1unitexclusionisstillOPENdespiteboundedmonicquinticandall15remaindersWIP. Generalqplus/otherintrinsicratios/fullcoverage/Koszulity/otherforms/fullAS4OPEN. Retain350priorvalidationcommandsandaddthisone,not351currentfullPASS;oldfivebroadresourcefailuresretained.',
      'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GENERAL_QPLUS_CLOSED_H_ACTUAL_J_MR_CAYLEY_FORMAL_PROPER_PARENT_MINOR_RANK_TWO_PHASE_UNIQUENESS',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'formal proper parent support / rank-two phase fixed certificate mismatch'
