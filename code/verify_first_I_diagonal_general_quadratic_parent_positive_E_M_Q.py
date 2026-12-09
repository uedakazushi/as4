#!/usr/bin/env python3
"""Original ThreeL necessary on the explicit scalar open of quadratic parents."""
import argparse,hashlib,json,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_quadratic_parent_rs_integer_Kronecker_positive import run,CACHE,SOURCE

WEIGHTS='research_inputs/first_I_diagonal_general_quadratic_parent_rs_positive_E_M_integer_Kronecker_weights.json.gz'
CERT='certificates/first_I_diagonal_general_quadratic_parent_original_threeL_necessary_on_explicit_Q125_open.json.gz'

def compute():
 st=time.monotonic();replay=run(WEIGHTS);assert replay['all_two_times210_phase_and_every_r_s_coefficient_exact'];assert replay['stride']>replay['verified_bivariate_degree_bounds'][1];assert replay['native_integer_polynomial_products']<=1000000
 Q=fmpq_poly(list(map(fmpq,replay['Q_in_s'])));assert Q.degree()==125;R=Q;factors=[fmpq_poly([0,1]),fmpq_poly([-1,1]),fmpq_poly([1,1]),fmpq_poly([1,6,1])];powers=[]
 for f in factors:
  exponent=0
  while not(R%f):R=R//f;exponent+=1
  powers.append(exponent)
 assert powers==[4,9,7,1]and R.degree()==103
 assert all(R.gcd(f).degree()==0 for f in factors)
 helper='code/first_I_diagonal_quadratic_parent_rs_integer_Kronecker_positive.py';pins=[SOURCE,WEIGHTS,helper,'certificates/first_I_diagonal_n1_plus_i_original_threeL_all_closed_three_parents.json.gz']
 cache=ROOT/CACHE
 if cache.exists():pins.append(CACHE)
 else:
  manifest=cache.with_name(cache.name+'.parts.json');m=json.loads(manifest.read_text());pins.append(str(manifest.relative_to(ROOT)));pins.extend(str((cache.parent/c['filename']).relative_to(ROOT))for c in m['chunks'])
 replay.pop('positive_weights');out={'status':'ORIGINAL_GENERAL_QUADRATIC_PLUS_I_PARENT_THREEL_NECESSARY_ON_EXPLICIT_Q125_OPEN_COMPLETE','scope':'OriginalmainPunitAS firstI diagonal n!=-1,0,3,regularu,intrinsicratio+i,quadraticparenth2-(n-1)h+1=0. NoThreeL orconstructedfamilyassumption.','fresh_full_native_integer_Kronecker_positive_replay':replay,'actual_scalar_Q_factor_order':['s','s-1','s+1','s2+6s+1'],'actual_scalar_Q_factor_powers':powers,'actual_remaining_degree103_scalar_factor_coefficients':[str(c)for c in R.coeffs()],'allclosed_open_argument':'Source160givesallclosedfull7kernel,ASrankC<=6necessaryall495Pf,originalPunitandoriginalThreeLzeroiffE/Mzero. NormalizedsourcePfworkingn!=-1,0,1,3. FreshALLQQ[r,s]coefficientidentities Q*T_E=sumW*F andQ*T_M=sumW*F,withonlynonzero rationalnumberdenominatorscleared. AtQ(s)!=0andPunit,originalE/MzerohenceThreeLzero. Prior158gluesn1atALLclosedvalues. Q=s4(s-1)9(s+1)7(s2+6s+1)*R103;thefirstthreefactorsarebaseunits. Thusonlys2+6s+1orR103zerosremainunprocessedbythisidentity.','proof_of_injectivity':'Everyinputproducthas sdegree<=157<256;thereforemonomialmapr^a*s^b->T^(256a+b)is injectiveontheentireresidualsupport. Exactintegerpolynomialequalityafterclearingnonzero rationalnumberdenominators provesEVERYoriginalbivariatecoefficient,notfinitepointequality.','limits':['ClosedrootsofR103ands2+6s+1notyetcovered. GeneralquadraticALLclosedThreeLnecessitynotclaimed.','Otherintrinsicratios,constructedfamilyrecognition,unconstructedPzero,otherformsandglobalAS4remainOPEN.','160sourceisapreviouslyverifieddependency;cachedrowbytesarerestoredonlywithitsfixedhashes. Finiteprofiles/packedsolveonlydiscoverweights;fullnativecoefficientreplayistheevidence.','Native1mproducts/40000bit/100kterms/24000degree,eachstreamedPfcombinationterm120s/whole600s/2GiBpreserved. Noaggregateallhistoricaldiscoveryproductclaim.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS originalquadraticparentThreeLnecessaryonQ125open;closedR103andq0remainOPEN','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'quadraticparentQ125positivecertificate mismatch'
