#!/usr/bin/env python3
"""Allclosed C=u, k=+-i original-AS exclusion from parameter necessities."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors import run as parameter
from first_I_diagonal_A_zero_C_equals_u_t_zero_positive_unit_replay import run as replay,INPUT
BASE='certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_k_square_plus_one_zero_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors','first_I_diagonal_A_zero_C_equals_u_t_zero_positive_unit_replay']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE)
 for path,h in base['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path
 (ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json').write_text(json.dumps(base['fresh_essential_quadratic_algebra_and_module'],indent=2)+'\n');s=parameter();p=replay(fresh=s);assert s['all_normalization_coefficients_exact']and p['all_n_r_k_coefficients_exact']and p['all_two_conjugates_retained']and p['no_parameter_poles'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE,INPUT,'code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_k_SQUARE_PLUS_ONE_ZERO_ORIGINAL_AS_EXCLUSION_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1C=u,k2+1=0:NOoriginalASallclosed. NativeonremainingkKJHLunitoutside n1,glue175n1/177k0/180K0/181J0/182H0/183L0. Bothk=+-i,alluroots;negativeNakGaussianconjugation.','fresh_parameter_only_norm_and_minors':s,'fresh_all_two_conjugate_positive_parameter_unit_identity':p,'logical_bridge':'Retained184actualfinitequadraticphasecover/32modulegeneratorsandworkingunitcoordinateswithallhashes. Freshsmalllinearnormand16tworowminorsgive17parameternecessitieswithoutanylinear-coefficientinverse. Exactmodk2+1imagesallsourcequotientmultiplybacks. InformalirreduciblequadraticcoefficientquotientQQ[k]/(k2+1),fullidentity(r-1)^3=sum17weights*sourceverifiedalln/r/kcoefficients. Eachweightkdegree<=1andonlynumericalrationaldenominators;bothconjugatesretained,nochosenembeddingorforeignpoles. Since(r-1)unitonregularu,necessitiescontradictAS. Doesnotassumeglobalk2+1unit,doesnotneedPtargetmembership. Allclosedgatesgluedbyretainedproofs.','retained_verification_scope':'184actualfullphaseandoriginalQ/Psourcesretainedliteralcertificate/hash,notfresh50swholeexecution. Parameternorm/minorsfreshnative,allk2+1closedimages/sourceandproductdivisionsandpositiveworkingunitidentityfreshnative.','resource_controls':'120smeaningfulstage/600swhole/2GiB;eachnative1mproducts/degree100/40000bits/100kterms. DiscoveryprincipalGB(r-1)^3notitselfproof;fixedpositiveunitidentityandactualsourcepullbacksproveexclusion. Nocapsraised,noexpectedgoldoverwritten.','remaining':'C=uclosedk2+1zeroASexcluded;K/J/H/L/Mclosedexclusionsretained. RemainingC=uKJHLM(k2+1)unitASrecognition/exclusionOPEN. NextclosedV(r,k)leadingcoefficientofn-cubicnormorfinitecubicncoefficientalgebraontVunit,notrepeatfailedgeneralGB. ProperA0K0S0/otherA0parents/Omega/projectiveboundaries/otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_C_EQUALS_U_k_SQUARE_PLUS_ONE_ZERO_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uk2+1zeroallclosedASexclusion certificate mismatch'
