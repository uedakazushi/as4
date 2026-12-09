#!/usr/bin/env python3
"""Fixed all-closed E-image ell-leading phase AS unit on qplus h=0."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_h_zero_n_leading_unit import compute as compute241,CERT as BASE241
from first_I_diagonal_qplus_h_zero_E_ell_leading_phase_unit import BASE240,INPUT,global_E_image,closed_V_zero_original_ell_source,literal_Y_unit_column_quotients,nine_positive_unit_and_global_V
CERT='certificates/first_I_diagonal_qplus_h_zero_closed_E_ell_leading_V_zero_all_AS_empty_original_ell_graph_nine_QQ_unit_weights_global_E_ell_leading_phase_unit.json.gz'
HELPERS=['first_I_diagonal_qplus_h_zero_E_ell_leading_phase_unit','verify_first_I_diagonal_qplus_h_zero_n_leading_unit','first_I_diagonal_qplus_h_zero_n_leading_unit','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute241();assert previous==archive(BASE241),'fresh241 WHOLE differs from fixed actual n-leading phase unit proof';fixed=archive(INPUT);E=global_E_image(previous);source=closed_V_zero_original_ell_source(previous);columns=literal_Y_unit_column_quotients(source,fixed);unit=nine_positive_unit_and_global_V(source,columns,fixed);assert unit['all_closed_original_h_zero_V_zero_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE241,BASE240,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'QPLUS_ENTIRE_H_ZERO_CLOSED_E_IMAGE_ELL_LEADING_V_ZERO_ALL_ORIGINAL_AS_EMPTY_ORIGINAL_ELL_POSITIVE_GRAPH_NINE_QQ_UNIT_WEIGHTS_GLOBAL_E_ELL_LEADING_PHASE_UNIT_COMPLETE','scope':'OriginalFirstI diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1/Aunit,actualkappa=i*k,f=k²+2k-1allconjugates. Wholeh0withH/r-s/Z/E/s-r²ASunits234/236/238/239/240andactualnleadingphaseunit241. Actualw=b/Z. Eimageprimitive=((s-r²)(s-r)²+sr*ell*V)/4,V=(s-r)+(k+2)r(r-1)w. ClosedV0alloriginalASempty=>Vandactualhomogeneousphase(s-r)Z+(k+2)r(r-1)bASunitonh0ONLY. EimageellLCandconstantbothunits. NOTwholeh0ASempty/ASsufficiency/fullAS4.',
 'fresh241_whole_n_leading_phase_unit_and_closed_n_leading_zero_AS_empty_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_global_E_image_actual_ell_linear_coefficients_and_positive_original_n_graph':E,
 'fresh_closed_V_zero_original_all15_w_graph_ell_leading_unit_and_positive_ell_homogeneous_maps':source,
 'fresh_literal_fifteen_actual_n_leading_Y_column_positive_quotients_without_Norm_computation':columns,
 'fresh_nine_full_QQ_all_two_positive_unit_identities_and_global_V_phase_unit':unit,
 'all_closed_original_h_zero_E_ell_leading_V_zero_AS_empty':True,
 'actual_E_ell_leading_phase_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,
 'E_ell_leading_phase_AS_unit_NOT_claimed_outside_h_zero':True,
 'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariables100/physical2ds+dr+dl<=100anddr+dl<=100/40000bit/100ktermsincludingphasecoeffrowtotal/2Mconstantcells. Actualκexpandedthroughk4fororiginalellhomogeneousQQgraphs; fullk2forliteralYquotientsandnineweights. Noκstoragealias. FixedproofNEVERcomputes/invertsNormofunknownnleadingorHimage. All15literalYquotientscheckedpositivewithprovedbaseunitdenominators. Fixedliteralweights,noGF/CRT/LLL/solver. Discovery262x270QQ[r],994028cells,rank188,inputr13,unknownn2/s4/r32actualcanonicalr4; onlyfullnativeQQcandidatebackmapsareproofinputs. Priorfull17QQ120.111sTIMEOUTandfailedell2s2/ell2s4/ell3s3GFprofilesretainednotextended.',
 'remaining':'Wholeh0ASsupport/exclusion/recognition remainsOPEN. ActualVunitisphase-dependent,notnewpure-parentunit. Generalh/h!=0/qplus/otherintrinsicratios/normalizationboundaries/fullcoverage/ASsufficiency/Koszulity/isomorphisms/otherforms/fullAS4OPEN. Old343necessarycommandsretainedwitholdfivebroadresourcefailuresdocumented; not344fullPASS.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_QPLUS_H_ZERO_E_ELL_LEADING_V_ZERO_ALL_AS_EMPTY_NINE_QQ_UNIT_GLOBAL_E_ELL_LEADING_PHASE_UNIT',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'closed E ell-leading phase AS exclusion/global unit fixed certificate mismatch'
