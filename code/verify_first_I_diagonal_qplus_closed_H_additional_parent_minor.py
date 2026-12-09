#!/usr/bin/env python3
"""Fixed further formal parent support and all-m x=3,y=5 AS exclusion."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_r_squared_plus_one_unit import compute as compute250,CERT as BASE250
from verify_first_I_diagonal_qplus_closed_H_formal_parent_minor import CERT as BASE249
from first_I_diagonal_qplus_closed_H_additional_parent_minor import INPUT,additional_parent_row,exact_entire_m_fibre
CERT='certificates/first_I_diagonal_qplus_closed_H_four_positive_parent_rows_all_formal_minors_strict_support_x_three_y_five_entire_m_original_AS_empty.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_additional_parent_minor','first_I_diagonal_qplus_closed_H_additional_parent_minor','verify_first_I_diagonal_qplus_closed_H_r_squared_plus_one_unit','first_I_diagonal_qplus_closed_H_r_squared_plus_one_unit','first_I_diagonal_qplus_closed_H_formal_parent_minor_source','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']
def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute250();assert previous==archive(BASE250),'fresh250 WHOLE differs from adopted closed actual r squared plus one unit';parent=archive(BASE249);assert hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh249_whole_formal_proper_parent_support_rank_two_unique_phase_sha256']
    fixed=archive(INPUT);positive=additional_parent_row(parent,fixed);fibre=exact_entire_m_fibre(parent,positive,fixed);assert fibre['entire_closed_x_three_y_five_all_m_original_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0)
    pins=[BASE250,BASE249,INPUT]+['code/'+name+'.py'for name in HELPERS]
    out={'status':'GENERAL_QPLUS_CLOSED_H_FOUR_POSITIVE_PARENT_ROWS_ALL_FORMAL_THREE_MINORS_STRICT_PARENT_SUPPORT_AND_WHOLE_X_THREE_Y_FIVE_ALL_M_ORIGINAL_AS_EMPTY_COMPLETE',
    'scope':'OriginalFirstIdiagonalmainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1,closedPARENTH0; entire actualJ parent Cayley chart249 and new r²+1ASunit250 retained. Allfour usual formal3minors of literal4x3 matrix vanish at every original AS point, giving a STRICT closed subset of the previous single-formal-minor parent upper bound. Entire closed x3,y5 parent fibre ASempty for all permitted m; equivalently r²+3r+1=0 and s=3r+1, both actual r roots/all u roots/actual k conjugates. Notdimension<=1/notwholeH0ASempty/notASsufficiency/fullAS4.',
    'fresh250_whole_closed_actual_r_squared_plus_one_AS_empty_global_parent_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh249_matched_whole_parent_chart_source_sha256':previous['fresh249_whole_formal_proper_parent_support_rank_two_unique_phase_sha256'],
    'fresh_single_additional_global_parent_row_all9_full_k2_positive_backmaps':positive,
    'fresh_exact_x_three_y_five_all_m_fibre_original_AS_empty_and_strict_parent_upper_bound_witness':fibre,
    'entire_closed_x_three_y_five_all_m_original_AS_empty':True,
    'all_four_formal_three_minors_necessary_at_every_original_closed_H_zero_AS_point':True,
    'strict_smaller_parent_closed_support_than_previous_single_formal_minor_upper_bound':True,
    'mathematical_bridge':'AnewliteralpositiverowfromtheSAMEselected12originalparitysourceshasnonzeroonlyphysicalB/B²/TBcolumns. Togetherwithadopted249threerowsitgives4x3parentmatrixA4annihilating(U1B,U2B²,U6TB),firstcomponentASunit. OrdinaryformaladjugatelemmaforcesALLfour3minorszeroatEVERYASpoint,includingrank<=1locus. Generalformalminorsnotexpanded. Specializex3,y5leavingmINDTERMINATE: allfourordinary3determinantsarecomputednativeasm-degree8polynomials. RemoveONLYprovedparentunitlinearfactorsfromfirstminor,leavingnonconstantdegree5F. VerifiedunivariateBezoutwithEACHparentgateandwithEACHnewminorhasnonzeronumericQ(k)constantgcdacrossbothkbranches. AtANYASpointintheENTIREx3/y5fibre,thefirstminorforcesF0andnewminorforcesconstantunit0,contradiction. ConverselyanabstractalgebraicclosurecontainsrootsofnonconstantF;gatecoprimalityplacesalltheserootsinthepreviousnecessaryparentunitopen,andnewminorcoprimalitymakesALLnewminorsnonzero. ThustheintersectionisSTRICTLYsmallerthanthepreviousnecessarysingle-minorparentupperbound. SuchparentrootsareNOTclaimedASpointsortohavephaseexistence. ThisdoesNOTproveglobalcoprimalityofgeneralformalminors,irreducibility,orglobaldimension<=1.',
    'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariables100/40000bit/100ktermsincludingALLphase/referencecoefficientsANDsourceweights/2Mconstantcells. Physicalgenuineinvariantparent4dm+3dx+2dy+2dw<=100;originalkunchangedf. Fullsingleadditionalrow9backmapsreference34496+input17025within100k; verificationofaDIFFERENTsinglepositivenecessaryconsequence,notclaimformerlyfailedfour-rowcombinedexpandedcertificatepasses. Generalfourformalminorsareusualmathematicaldeterminants,notexpandedover-capobjectsorstoragealiases. Onlyexactx3/y5entirem-specializationisexpanded; fullk²nativeproductsretainedandnumericQ(k)inversesexplicit. Fixednosolver/GF/CRT/RR/CAS; unfixedfinitepointsarenotevidenceforASexclusionatotherm: polynomialBezoutidentitiesproveALLm. No unknownparentminororconjugateNorminverted.',
    'remaining':'Newclosedall-four-minorsparentupperboundstillrequiresASexclusion/recognition. Closedx3/y5isresolvedforALLm,notallx/y. No global dimension<=1 or general-formal-minor coprimality claim. Generalqplus/otherintrinsicratios/fullcoverage/ASexistence/sufficiency/isomorphisms/otherforms/fullAS4 OPEN. Retain352 priorrequiredvalidationcommandsandaddthisone; oldfivebroadresourcefailuresremain, not353currentfullPASS.',
    'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GENERAL_QPLUS_CLOSED_H_FOUR_FORMAL_PARENT_MINORS_STRICT_SUPPORT_WHOLE_X_THREE_Y_FIVE_ALL_M_AS_EMPTY',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'additional formal parent minors and whole x3/y5 fibre fixed certificate mismatch'
