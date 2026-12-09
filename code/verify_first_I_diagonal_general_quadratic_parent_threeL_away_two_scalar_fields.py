#!/usr/bin/env python3
"""All-closed original ThreeL necessity away t2=2 and6t2=25."""
import argparse,hashlib,json,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_quadratic_parent_rs_integer_Kronecker_positive import run,SOURCE

PRIOR='certificates/first_I_diagonal_general_quadratic_parent_original_threeL_necessary_on_explicit_Q125_open.json.gz'
SECOND='research_inputs/first_I_diagonal_general_quadratic_parent_rs_positive_E_M_second_integer_Kronecker_weights.json.gz'
CERT='certificates/first_I_diagonal_general_quadratic_parent_original_threeL_away_two_scalar_fields.json.gz'

def compute():
 st=time.monotonic();prior=archive(PRIOR)
 for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 second=run(SECOND);assert second['all_two_times210_phase_and_every_r_s_coefficient_exact'];Q1=fmpq_poly(list(map(fmpq,prior['fresh_full_native_integer_Kronecker_positive_replay']['Q_in_s'])));Q2=fmpq_poly(list(map(fmpq,second['Q_in_s'])));assert [Q1.degree(),Q2.degree()]==[125,108]
 g,A,B=Q1.xgcd(Q2);assert max(max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())for poly in [g,A,B]for c in poly.coeffs())<=40000;assert A*Q1+B*Q2==g and g.degree()==24;remainder=g;powers=[]
 for f in [fmpq_poly([0,1]),fmpq_poly([-1,1]),fmpq_poly([1,1])]:
  k=0
  while not(remainder%f):remainder=remainder//f;k+=1
  powers.append(k)
 q0=fmpq_poly([1,6,1]);H=fmpq_poly([1,-98,1]);assert powers==[4,9,7]and remainder==q0*H
 s=fmpq_poly([0,1]);assert 4*(1+s)**2-2*(1-s)**2==2*q0;assert 24*(1+s)**2-25*(1-s)**2==-H
 second.pop('positive_weights');pins=[PRIOR,SECOND,SOURCE,'code/first_I_diagonal_quadratic_parent_rs_integer_Kronecker_positive.py'];out={'status':'ORIGINAL_GENERAL_QUADRATIC_PLUS_I_PARENT_THREEL_NECESSITY_AWAY_TWO_SCALAR_FIELDS_COMPLETE','scope':'OriginalmainPunitAS firstI diagonal n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i,quadraticparent. OriginalThreeLnecessaryatEVERYclosedcoefficientwhent2!=2and6t2!=25. Prior158alreadyhandlesn1atALLclosedt. NoThreeL/constructedfamilyassumption.','prior_first_positive_certificate':PRIOR,'fresh_second_positive_full_native_integer_Kronecker_replay':second,'actual_Q_degrees':[125,108],'actual_common_Q_gcd_coefficients':[str(c)for c in g.coeffs()],'actual_gcd_Bezout_first_coefficients':[str(c)for c in A.coeffs()],'actual_gcd_Bezout_second_coefficients':[str(c)for c in B.coeffs()],'all_Bezout_polynomial_coefficients_exact':True,'actual_gcd_unit_factor_order':['s','s-1','s+1'],'actual_gcd_unit_factor_powers':powers,'actual_remaining_scalar_quartic_coefficients':[str(c)for c in remainder.coeffs()],'actual_remaining_two_field_polynomials':[[str(c)for c in q0.coeffs()],[str(c)for c in H.coeffs()]],'allclosed_cover_argument':'EachnativepositiveidentityQj(s)*T_E/M=sumWj_i*actualnecessaryPf_iandPunitforcesE/MzeroonDj. ExactQQ[s]Bezoutg=AQ1+BQ2provesD(Q1)unionD(Q2)=D(g). Onlybaseunits s4(s-1)9(s+1)7times(s2+6s+1)(s2-98s+1)remain. Witht=2(1+s)/(1-s),thetwoquadraticsareequivalentt2=2and6t2=25. Source160originalThreeLiffE/MzerothengivesnecessityatALLotherclosedr,s. N1gluedfromcompleted158. No103degreeexceptionremainsoutside thesetwoquadratics.','remaining':'ThetwoclosedquadraticsforgeneralquadraticparentsareSTILLOPEN. Finiteclosedguides:att2=2,quarticPL0inPfspanandPL1not;beta*bothPLinPf*linearspan. Att2=25/6,bothPLinPfspan. Thesefiniteguidesarenotcharzeroproofs. Otherintrinsicratios/constructedrecognition/unconstructedPzero/otherforms/globalAS4remainOPEN.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS originalquadraticparentThreeLallclosedawayt2twoandt2_25over6','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'quadraticparentawaytwoscalarfieldscertificate mismatch'
