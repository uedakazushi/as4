#!/usr/bin/env python3
"""Positive length-three parent-position recognition at kappa=-i.

Only stated e0 chart and pole open; actual P is NOT identically zero on
its two support source families. No AS sufficiency or exclusion there.
Existing native100/scalar1600,bit/term/product/stage/whole/memory caps.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_full_original_J_descent import construct
from first_I_diagonal_full_original_C_coefficient_frame import run as frame
from first_I_diagonal_parent_incidence_Cframe_source import run as parent
from first_I_diagonal_minus_i_parent_radical_module_small_pivot import run as module
from first_I_diagonal_minus_i_parent_support_kernel import run as support
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_parent_length_three_support_on_explicit_open.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));d=construct();f=frame();p=parent();m=module();ll=support('linear');qq=support('quadratic');signal.alarm(120);K=Field(*sp.symbols('n s'));n,s=[K(a)for a in K.parameters];z,o=K.zero,K.one
 def dec(c):
  pol=lambda a:K.context.from_dict({tuple(mm):fmpq(v)for mm,v in a});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
 bp=[(n*s-2*n-s*s+s)/2,(s-2)*(-n+s*s+s),-s*(s*s-4)*(n+s-1)/2];assert list(map(dec,m['b_polynomial_in_c']))==bp;lin=[-o,s+2];quad=[-n+s+1,-2*(s*s-4),(s*s-4)*(n+s-1)];cp=[z]*4
 for i,a in enumerate(lin):
  for j,b in enumerate(quad):cp[i+j]+=a*b
 assert list(map(dec,m['c_characteristic_polynomial_low_to_high']))==[a/cp[3]for a in cp];disc=quad[1]*quad[1]-4*quad[0]*quad[2];assert disc==4*(s*s-4)*(n-3)*(n+1);root=1/(s+2);collision=sum((a*root**j for j,a in enumerate(quad)),z);assert collision==4*(3-n)/(s+2);assert ll['actual_main_P']and qq['actual_main_P']and not ll['actual_P_restricted_to_kernel_identically_zero']and not qq['actual_P_restricted_to_kernel_identically_zero'];D=K.context.constant(1)
 def walk(v):
  nonlocal D
  if isinstance(v,dict):
   if set(v)=={'real','imag','den'}:
    q=K.context.from_dict({tuple(mm):fmpq(c)for mm,c in v['den']});D=D*(q//D.gcd(q))
   else:
    for a in v.values():walk(a)
  elif isinstance(v,list):
   for a in v:walk(a)
 walk(m);factors=[(str(a/a.leading_coefficient()),int(e))for a,e in D.factor()[1]];assert set(a for a,e in factors)=={'s - 2','s + 2','n + s - 1'};old='certificates/first_I_diagonal_minus_i_parent_nonempty_incidence_open_Pzero_exclusion.json.gz';prior=archive(old)
 for a,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/a).read_bytes()).hexdigest()==sha,a
 pins=['code/first_I_diagonal_minus_i_parent_radical_module_small_pivot.py','code/first_I_diagonal_minus_i_parent_support_kernel.py','code/first_I_diagonal_full_original_J_descent.py','code/first_I_diagonal_full_original_C_coefficient_frame.py','code/first_I_diagonal_parent_incidence_Cframe_source.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_primitive_tower_rows.py',old,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_PARENT_OPEN_EXCLUSION.tex'];out={'status':'ORIGINAL_MINUS_I_MAINPUNIT_PARENT_E0_CHART_RECOGNIZED_IN_EXPLICIT_ETALE_THREE_POSITION_SUPPORT','base':'n!=-1,0,1,3;t(t2-4)(n+t-1)unit;sourceNakayama+i;v=(0,t-2,0,1),e=(1,b,c,0),kappa=-i.','fresh_whole_original_J_descent':d,'fresh_actual_C_frame':f,'fresh_original_parent_source':p,'fresh_positive_radical_module':m,'exact_b_polynomial_in_c':[encode(a)for a in bp],'exact_c_support_polynomial_low_to_high':[encode(a)for a in cp],'quadratic_discriminant':encode(disc),'linear_quadratic_collision_result':encode(collision),'length3_etale':'The support cubic is the productofthelinearc(t+2)-1 andthequadratic(t2-4)(n+t-1)c2-2(t2-4)c-n+t+1.The quadratic discriminantis4(t2-4)(n-3)(n+1),anditsvalueatc=1/(t+2)is4(3-n)/(t+2).Thus the threepositionsaredistinct onstatedbase.','all_positive_module_actual_endpoint_pole_factors':factors,'positive_geometric_proof':'LetN=CSS*S_v(e).PunitandS_v(e)!=0implyN!=0.Thefresh1440positivecoefficientidentitiesexpressall6N intheselected3Nmodtheoriginalparentrows,andmultiplicationbyb,c onthese3isgivenbycommutingmatricesB,C.B=beta0I+beta1C+beta2C2,andtheexactCHidentityisverified.ThusnonzeroNselectedforcesb=beta(c)andthesupportcubic=0.NoprovisionalrankminororRfactorisneeded.','fresh_linear_support_six_phase_source':ll,'fresh_quadratic_support_six_phase_source':qq,'essential_limit_correction':'The actual mainP is NOT identicallyzero on either ofthethree-position linear/quadratic supportfamilies.The genericopenexclusionofrevision140 must NOT beextended tothesespecialparentpositionswithoutoriginalQ/Pf conditions.','limits':['Only thee0unitparentchart andn+t-1unitbaseisrecognized.Theparameterpole,otherprojectiveparentcharts,n0/n1 remainOPEN.','Thetwo generic sixphase supportfamiliesarenecessary linearparentcandidates,not ASregularity assertions.TheoriginalQandPf conditions remain tobesolved.','Noallclosedminus-iexclusion,noall-ASkappa=i,nofullcandidateexhaustionorcompleteAS4claim.'],'pinned_inputs':{a:hashlib.sha256((ROOT/a).read_bytes()).hexdigest()for a in pins}};signal.alarm(0);assert time.monotonic()-st<600;print('PASS original -i parent e0 chart exact etale length3 recognition','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'minus-i parent length3 support certificate mismatch'
