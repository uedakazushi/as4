#!/usr/bin/env python3
"""C=u,K0: allclosed original-AS exclusion with full all-ratio parent kernel.
Fresh parent/triple-unit kernel/Q15/three positive S pivots, actualP,
both-root Horner map and five fully native positive unit identities.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_all_ratio_remaining_parent import run as parent
from first_I_diagonal_A_zero_C_equals_u_all_ratio_unit_four_kernel import run as four
from first_I_diagonal_A_zero_C_equals_u_all_ratio_original_Q_four import run as Qfour
from first_I_diagonal_A_zero_C_equals_u_positive_SF_unit_frame import run as SF
from first_I_diagonal_A_zero_C_equals_u_positive_SF_SG_unit_frame import run as SG
from first_I_diagonal_A_zero_C_equals_u_positive_three_S_unit_frame import run as Sb
from first_I_diagonal_A_zero_C_equals_u_actual_principal_P_four import run as Pf
from first_I_diagonal_A_zero_C_equals_u_K_zero_affine_Horner_source import run as source
from first_I_diagonal_A_zero_C_equals_u_K_zero_positive_replay import run as replay
SEVEN='certificates/first_I_diagonal_parent_A_zero_C_zero_k_zero_original_AS_exclusion_all_closed.json.gz'
ZERO='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
K0='certificates/first_I_diagonal_A_zero_K_closed_original_AS_parent_support_and_C_zero_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
INPUT='research_inputs/first_I_diagonal_C_equals_u_K_zero_allclosed_positive_weights.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_K_zero_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_all_ratio_remaining_parent','first_I_diagonal_A_zero_C_equals_u_all_ratio_unit_four_kernel','first_I_diagonal_A_zero_C_equals_u_all_ratio_original_Q_four','first_I_diagonal_A_zero_C_equals_u_positive_SF_unit_frame','first_I_diagonal_A_zero_C_equals_u_positive_SF_SG_unit_frame','first_I_diagonal_A_zero_C_equals_u_positive_three_S_unit_frame','first_I_diagonal_A_zero_C_equals_u_actual_principal_P_four','first_I_diagonal_A_zero_C_equals_u_K_zero_affine_Horner_source','first_I_diagonal_A_zero_C_equals_u_K_zero_positive_replay','first_I_bounded_sparse_functionfield_weights']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(SEVEN)
 for path in(SEVEN,ZERO,K0,N1):
  p=archive(path)
  for name,h in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 seeds={'parent_A_zero_unit_source':old['fresh_A_zero_unit_parent_source'],'parent_A_zero_actual_nil_pairing':old['fresh_actual_nil_pairing'],'parent_A_zero_seven_beta_Q_source':old['fresh_A_zero_seven_beta_original_Q_source']}
 for name,data in seeds.items():(ROOT/('work/'+name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
 p=parent();f=four();q=Qfour();sf=SF();sg=SG();sb=Sb();pf=Pf();s=source();r=replay(fresh_texts=s['actual_original_positive_quadric_source_texts']);assert [sf['rank'],sg['rank'],sb['rank']]==[1,2,3];assert sorted(len(c['modulus_coefficients'])-1 for c in r['actual_four_closed_coefficient_unit_identities'])==[1,4,14,26];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[SEVEN,ZERO,K0,N1,INPUT,'code/first_I_diagonal_parent_A_zero_unit_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py','code/first_I_diagonal_A_zero_k_zero_positive_support_replay.py','code/first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_K_ZERO_ORIGINAL_AS_EXCLUSION_AND_ALL_RATIO_PARENT_FOUR_KERNEL_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,positiveNak+i,kappa=i*k,k2!=1,A0D1C=u,K=u2*k-k2-k-1=0. Newproofoutside n1,glue175 n1. k unit derivedONK0;negativeNakbyGaussianconjugate withkappa=-i*k. ParentfourkernelandthreepositiveSunitpivotsalsoestablishedALLnonzerok,k2!=1,withoutKcondition.','fresh_original_C_equals_u_three_parent_rows_and_two_pivots':p,'fresh_allclosed_C_equals_u_unit_triple_four_kernel':f,'fresh_original_Q15_on_four_source':q,'fresh_positive_SF_unit_frame':sf,'fresh_positive_SF_SG_unit_frame':sg,'fresh_positive_three_S_unit_frame':sb,'fresh_actual_P_and_global_phase_inverse':pf,'fresh_actual_closed_K_all_original_positive_affine_source':s,'fresh_five_allclosed_positive_unit_identities':r,'logical_bridge':'ActualASbeta!=0 givesb!=0. C=u parentspecializationkeepsk,twounitpivots0/1. Residualcolstriple(-H3,H4,u2H6)unimodular: H4-H3-2u2H6=-2J,J=u2-2k-1;H6=(k+1)(n+u2)+J;H3=(k+1)(u2-1)-u4J+(n+u2)V. Explicitunit-columnmatrix/inverse yieldsfullfourkernel,all12parentzero/16extractor/49coverage. PositiveQ coefficientpairsbuildunitSF,SG,Sb withONLYbase+k units: squarecoefficientJ2andA*J-B, square(n+u2)2and u2*J*(n+u2)+B, thenq=k2+2k-1,h=3k2-1 with(9k+3)q-(3k+7)h=4. OnK0setS=s,F=u*f,G=g,b=u viahomogeneityandbetaunit;allrowu paritiesremovedbyunits. u2=(k2+k+1)/kHornerhomomorphismkeepsbothuroots,18positiveQnecessitiesinQQ[n,s,f,g,k]. DerivedunitsONK0:k,T=k2+k+1,k2+1 fromregularu. GenericcoefficientQQ(k)nativepositiveunit1identitydenonlyworkingfactorsplus3k+7,F4,F14,F26. Onallfourforeignquotientalgebrasdegree1/4/14/26,fullnativepositiveunit1identitiescoverall45roots. HenceoriginalQcannotallvanishatASpoint. NoC=uKunitexclusionclaimed.','actual_P_role':'FreshactualP=b2*LPandfullglobal12inverseverified,notneededforfinalQ-onlyunitcontradiction. Pmembershipcandidatesnotproof.','retained_verification_scope':'GlobalA0sevenparent/phase/Cb176literalhashretained,notentireoldregeneration. AllnewC=uparentkernel,Q15,threepositiveunitframes,actualP,Hornercoeffmapandfiveunitidentitiesfreshnativechar0. n1/rankBv2/intrinsicratioatlas andderivedK0unitproofs retaineddependencies.','resource_controls':'120smeaningfulstage/600swhole/2GiB;native1mproducts/degree100/40000bits/100kterms perstage. TermexpandedKmap120STOPreplacedbydistinctHorneralgorithm,notlongercap. RecursiveASTfailureanditerativeAST120STOPpreserved; sparseexplicitcoefficientdecodingavoidsrepeatedmultivariableprefixgcdswithoutchangingdegree/bit/productcaps. Genericnativekdegree90. Closeddegreesmax50 andallrootsembeddingscovered. NoCASinverifier.','remaining':'C=uK0ASexcluded,currentdomain. Combined178/179 K0remainingA0ASparentsmustproperC(u-C)!=0,S0=n*u*k+C*(3k2+3k+1)=0. ThatproperK0supportstillunclassified. C=uK!=0andgeneralA0Kunitotherparents/Omega/projectiveboundary,otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}};print('PASS_ALL_CLOSED_C_EQUALS_U_K_ZERO_ORIGINAL_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uK0allclosedASexclusioncertificate mismatch'
