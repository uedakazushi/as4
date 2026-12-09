#!/usr/bin/env python3
"""All projective parent charts at -i reduce to an etale3 plus one point.

n!=-1,0,1,3;t(t2-4)unit. New e2chart, reciprocity and both pole/parent
boundary positive exclusions close the previous e0/n+t-1 chart gaps.
No AS admission/exclusion at the four surviving positions. Old bounds.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_full_original_J_descent import construct
from first_I_diagonal_full_original_C_coefficient_frame import run as frame
from first_I_diagonal_parent_incidence_Cframe_source import run as parent
from first_I_diagonal_minus_i_parent_radical_module_e2_chart import run as e2module
from first_I_diagonal_minus_i_parent_boundary_source import run as boundary
from first_I_diagonal_minus_i_parent_pole_boundary_positive import run as positive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_parent_global_projective_etale_four_position_atlas.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));d=construct();f=frame();p=parent();m=e2module();sources={br:boundary(br)for br in['Bpoint','Apole','Cpole']};positives={br:positive(br)for br in['Apole','Cpole']};signal.alarm(120);old='certificates/first_I_diagonal_minus_i_parent_length_three_support_on_explicit_open.json.gz';prior=archive(old)
 for a,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/a).read_bytes()).hexdigest()==sha,a
 K=Field(*sp.symbols('n s'));n,s=[K(a)for a in K.parameters];z,o=K.zero,K.one;T=s*s-4;Dplus=n+s-1;Dminus=n-s-1
 def dec(q):
  pol=lambda a:K.context.from_dict({tuple(mm):fmpq(v)for mm,v in a});return K(GaussianMultivariateFraction(K.native,pol(q['real']),pol(q['imag']),pol(q['den'])))
 ba=list(map(dec,prior['exact_b_polynomial_in_c']));fa=list(map(dec,prior['exact_c_support_polynomial_low_to_high']));bc=[-(s-2)*(n*s+2*n+s*s+s)/2,-n+s*s-s,-s*(-n+s+1)/(2*(s+2))];assert list(map(dec,m['b_polynomial_in_c']))==bc;lin=[-s-2,o];quad=[T*Dplus,-2*T,-n+s+1];fc=[z]*4
 for i,a in enumerate(lin):
  for j,b in enumerate(quad):fc[i+j]+=a*b
 assert list(map(dec,m['c_characteristic_polynomial_low_to_high']))==[a/fc[3]for a in fc];assert fc[::-1]==[-a for a in fa];change=[bc[2],bc[1]-ba[0],bc[0]-ba[1],-ba[2]];assert change==[s*a/(2*(s+2))for a in fa];assert Dplus-Dminus==2*s;discriminant=quad[1]*quad[1]-4*quad[0]*quad[2];assert discriminant==4*T*(n-3)*(n+1);collision=sum((a*(s+2)**j for j,a in enumerate(quad)),z);assert collision==4*(3-n)*(s+2);D=K.context.constant(1)
 def walk(v):
  nonlocal D
  if isinstance(v,dict):
   if set(v)=={'real','imag','den'}:
    q=K.context.from_dict({tuple(mm):fmpq(c)for mm,c in v['den']});D=D*(q//D.gcd(q))
   else:
    for a in v.values():walk(a)
  elif isinstance(v,list):
   for a in v:walk(a)
 walk(m);factors=[(str(a/a.leading_coefficient()),int(e))for a,e in D.factor()[1]];assert set(a for a,e in factors)=={'s - 2','s + 2','n - s - 1'}
 for br,r in positives.items():
  assert r['source_degree_in_parent_b']==1 and r['all_original_N_coefficient_identities_exact_zero'];allowed={str(fmpq_poly([0,1])),str(fmpq_poly([-2,1])),str(fmpq_poly([2,1]))};assert all(str(fmpq_poly(list(map(fmpq,a))))in allowed for a,e in r['actual_final_univariate_denominator_factors'])
 pins=['code/first_I_diagonal_minus_i_parent_radical_module_e2_chart.py','code/first_I_diagonal_minus_i_parent_boundary_source.py','code/first_I_diagonal_minus_i_parent_pole_boundary_positive.py','code/first_I_diagonal_full_original_J_descent.py','code/first_I_diagonal_full_original_C_coefficient_frame.py','code/first_I_diagonal_parent_incidence_Cframe_source.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_primitive_tower_rows.py',old,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_PARENT_LENGTH_THREE_SUPPORT.tex'];out={'status':'ORIGINAL_MINUS_I_PARENT_ALL_PROJECTIVE_CHARTS_COVERED_BY_EXPLICIT_ETALE_FOUR_POSITION_GEOMETRIC_ATLAS','base':'n!=-1,0,1,3;t(t2-4)unit;Nakayama+i,kappa=-i;v=(0,t-2,0,1);e=(A,B,C,0)upscalar.','fresh_full_original_J_descent':d,'fresh_actual_C_frame':f,'fresh_parent_incidence_source':p,'fresh_second_e2_parent_chart_positive_module':m,'second_chart_e':['c','b','1','0'],'second_chart_b_polynomial_in_c':[encode(a)for a in bc],'second_chart_c_support_polynomial_low_to_high':[encode(a)for a in fc],'all_second_chart_actual_endpoint_pole_factors':factors,'quadratic_discriminant':encode(discriminant),'linear_quadratic_collision_result':encode(collision),'exact_two_chart_gluing':{'coordinates':'e0chart(1,bA(c),c)and e2chart(d,bC(d),1);d=1/c','cubic_reciprocity':'c3*fC(1/c)=-fA(c)all4coefficients','b_reciprocity':'c2*bC(1/c)-c*bA(c)=t/(2(t+2))*fA(c)all4coefficients','parameter_open_cover':'Dplus-Dminus=2tunit,soDplusunit orDminusunit coversallbase.'},'fresh_original_boundary_sources':sources,'fresh_positive_boundary_N_exclusions':positives,'boundary_closed_scope':'Apole:n=1-t,e=(1,b,0,0);Cpole:n=1+t,e=(0,b,1,0).The originalN=CSS*S is a positive bdegree<=1combinationofparentrows,withonlyt,t±2denominators.ThusN0whileS!=0,contradictingPunit for every closedb and every allowedt.','global_geometric_coverage_proof':'IfAunitandDplusunit,useadoptede0atlas.IfAunit,Dplus0andC0,theApolepositiveidentityexcludes;ifCunitthenDminus=-2tunitandnewe2atlasapplies.IfA0andCunit,Dminusunitusesnewe2atlas;Dminus0isCpoleexcluded.IfA=C0,theonlyparentis[0:1:0].The two explicit degree3etale atlases glue onDplusDminusunit bytheexactreciprocityidentitiesandavoid[0:1:0].Hence everygeometricoriginalPunitminus-iparent liesinthisgloballyetale3plusonedisjointconstantpoint.','limits':['Necessarygeometricparentpositioncoverageonly,not an incidence-scheme equivalence or AS sufficiency.','AS admission/exclusionatthese3plus1positions,n0/n1,otherkappa,fulloriginalsourceexhaustion,otherforms andcompleteAS4remainOPEN.'],'pinned_inputs':{a:hashlib.sha256((ROOT/a).read_bytes()).hexdigest()for a in pins}};signal.alarm(0);assert time.monotonic()-st<600;print('PASS original -i global projective etale four-position necessary atlas','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'minus-i global parent4 atlas certificate mismatch'
