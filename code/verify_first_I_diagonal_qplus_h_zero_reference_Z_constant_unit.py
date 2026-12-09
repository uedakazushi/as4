#!/usr/bin/env python3
"""Fixed all-closed h=0 reference constant E=0 AS exclusion and E AS unit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_h_zero_Z_unit import compute as compute238,CERT as BASE238
from first_I_diagonal_qplus_h_zero_reference_Z_constant_unit import BASE237,INPUT,closed_reference_constant_zero_original_source,closed_reference_constant_positive_unit_and_global_E
CERT='certificates/first_I_diagonal_qplus_h_zero_closed_reference_Z_constant_E_zero_all_AS_empty_four_QQ_unit_weights_global_E_unit_monic_Z_quadratic_unit_constant_and_Z_inverse.json.gz'
HELPERS=['first_I_diagonal_qplus_h_zero_reference_Z_constant_unit','verify_first_I_diagonal_qplus_h_zero_Z_unit','first_I_diagonal_qplus_h_zero_Z_unit','first_I_diagonal_qplus_h_zero_r_equals_s_and_monic_n','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute238();assert previous==archive(BASE238),'fresh238 WHOLE differs from fixed Z ASunit source';fixed=archive(INPUT);source=closed_reference_constant_zero_original_source(previous,fixed);unit=closed_reference_constant_positive_unit_and_global_E(source,fixed);assert unit['E_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE238,BASE237,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'QPLUS_ENTIRE_H_ZERO_CLOSED_REFERENCE_Z_CONSTANT_E_ZERO_ALL_ORIGINAL_AS_EMPTY_FOUR_QQ_POSITIVE_UNIT_WEIGHTS_GLOBAL_E_AS_UNIT_MONIC_Z_QUADRATIC_UNIT_CONSTANT_EXPLICIT_Z_INVERSE_COMPLETE','scope':'OriginalFirstI diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1/Aunit,actualkappa=i*k,f=k²+2k-1allconjugates. Wholeh0withprovedH/r-s/ZASunits234/236/238. ActualE=r(s-r)n+r(s-1)l-(s-r)(r²+r+1). ClosedE0ASempty=>EASunitonh0ONLY; globalmonicZquadconstantunitandexplicitZinverse. Noentireh0ASempty/generalhunit/ASsufficiency/fullAS4claim.','fresh238_whole_closed_Z_zero_AS_empty_and_global_h_zero_Z_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh_closed_E_zero_actual_n_and_Z_graphs_original_all15_and_all30_positive_Y_elimination':source,'fresh_four_full_QQ_unit_weights_global_E_unit_and_monic_Z_quadratic_inverse':unit,'all_closed_original_h_zero_E_zero_AS_empty':True,'E_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,'E_AS_unit_NOT_claimed_outside_h_zero':True,'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/eachactualvariable100/physical2ds+dr+dl<=100anddr+dl<=100/40000bit/100ktermsincludingphaserowtotal/2Mconstantcells. Actualκfullnativek2beforef. Fourliteralweights,noGF/CRT/LLL/solver. InvertreferenceqonlyAFTE_REunitproved; itsnormisconstant7timesknownparameterunitsincludingactualE², notunknownN/Joperatornorm.','remaining':'Wholeh0ASsupport/exclusion/recognition remainsOPEN, nowH/r-s/Z/EASunits. ActualbinaryquadmonicreferencecontainsZinverse. Generalh/h!=0/qplus/otherintrinsicratios/normalizationboundaries/fullcoverage/ASsufficiency/Koszulity/isomorphisms/otherforms/fullAS4OPEN. Allold340requiredcommandsretainedwithfiveoldbroadresourcefailuresdocumented; not341fullPASS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_QPLUS_H_ZERO_REFERENCE_CONSTANT_E_ZERO_ALL_AS_EMPTY_FOUR_QQ_UNIT_GLOBAL_E_AND_Z_INVERSE',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'h0/reference E0 ASempty/global E unit fixed certificate mismatch'
