#!/usr/bin/env python3
"""Exact nonempty original -i parent-incidence open excluded by P=0.

Also original Q15 J-closure and smaller full actual-C frame. Source100degree/
40000bit/100000terms/1mproducts;scalarCramer1600 unchanged;120s/600s/2GiB.
Closed residual minors and other ratios are expressly OPEN.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_full_original_J_descent import construct
from first_I_diagonal_full_original_C_coefficient_frame import run as frame
from first_I_diagonal_original_Q_reflection_closure import run as closure
from first_I_diagonal_parent_incidence_Cframe_source import run as parent
from first_I_diagonal_minus_i_parent_linear_syzygies import run as syzygies
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_parent_nonempty_incidence_open_Pzero_exclusion.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));q=closure();d=construct();f=frame();p=parent();l=syzygies();signal.alarm(120);K=Field(*sp.symbols('n s'));z,o=K.zero,K.one
 def dec(c):
  pol=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
 def par(q):
  def pol(pp,degree):
   out={}
   for m,c in pp:
    assert sum(m[2:4])<=1
    if tuple(m[2:4])==degree:out[tuple(m[:2])]=out.get(tuple(m[:2]),fmpq(0))+fmpq(c)*(-1)**int(m[4])
   return K.context.from_dict({m:c for m,c in out.items()if c})
  assert not q['imag'];den=pol(q['den'],(0,0));return[K(GaussianMultivariateFraction(K.native,pol(q['real'],a),K.native.polynomial_zero,den))for a in[(0,0),(1,0),(0,1)]]
 Cb=[[[dec(c)for c in row]for row in C]for C in f['new_C_basis']];L=[[[dec(c)for c in row]for row in a]for a in l['phase_by_e_by_six_syzygies']];S=[par(c)for c in p['g_div_i'][:6]];M=[[[c for c in par(q)]for q in row]for row in p['original_parent_phase_matrix']];checks=[]
 for h in range(6):
  for a in range(6):
   for ee in itertools.combinations_with_replacement(range(3),2):
    out=z
    for x,y in itertools.product(range(3),repeat=2):
     if sorted([x,y])!=list(ee):continue
     for j in range(12):
      for b in range(6):
       if Cb[j][a][b]and L[j][x][h]and S[b][y]:out+=Cb[j][a][b]*L[j][x][h]*S[b][y]
    assert not out
  checks.append({'syzygy':h,'all36_CSS_times_symmetric_derivative_coefficients_exact_zero':True})
 P0=1009
 def sample(c):
  assert not c.imag
  ev=lambda a:sum(int(v.numerator)%P0*pow(int(v.denominator)%P0,-1,P0)*pow(2,int(m[0]),P0)*pow(3,int(m[1]),P0)for m,v in a.to_dict().items())%P0
  den=ev(c.den);assert den;return ev(c.real)*pow(den,-1,P0)%P0
 def select(A):
  R,rk=nmod_mat(A,P0).rref();pv=[next(j for j in range(len(A[0]))if R[i,j])for i in range(rk)];TR,tr=nmod_mat([[A[i][j]for i in range(len(A))]for j in pv],P0).rref();assert tr==rk;rows=[next(j for j in range(len(A))if TR[i,j])for i in range(tr)];mat=nmod_mat([[A[i][j]for j in pv]for i in rows],P0);det=int(mat.det());assert det;return rows,pv,det
 evL=[[sum(sample(L[j][e][h])*v for e,v in enumerate([1,3,5]))%P0 for h in range(6)]for j in range(12)];evM=[[sum(sample(M[a][j][e])*v for e,v in enumerate([1,3,5]))%P0 for j in range(12)]for a in range(12)];lr,lc,ld=select(evL);mr,mc,md=select(evM);assert len(lr)==5 and len(mr)==7
 # Actual endpoint poles only: intermediate Gauss pivots are not closure assumptions.
 D=K.context.constant(1)
 def walk(v):
  nonlocal D
  if isinstance(v,dict):
   if set(v)=={'real','imag','den'}:
    pp=K.context.from_dict({tuple(m):fmpq(c)for m,c in v['den']});D=D*(pp//D.gcd(pp))
   else:
    for a in v.values():walk(a)
  elif isinstance(v,list):
   for a in v:walk(a)
 walk(f['new_C_basis']);walk(l['phase_by_e_by_six_syzygies']);fac=[(str(a/a.leading_coefficient()),int(e))for a,e in D.factor()[1]];assert set(a for a,e in fac)=={'s','s - 2','s + 2','n^4 - n^3 - n^2 - n + 2*s^4 - 12*s^2 + 16'};assert all(c['den']==[[[0,0],'1']]for row in q['original_JQ_to_original_Q_transform']for c in row)
 pins=['code/first_I_diagonal_full_original_J_descent.py','code/first_I_diagonal_full_original_C_coefficient_frame.py','code/first_I_diagonal_original_Q_reflection_closure.py','code/first_I_diagonal_parent_incidence_Cframe_source.py','code/first_I_diagonal_minus_i_parent_linear_syzygies.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json','certificates/first_I_diagonal_intrinsic_parent_ratio_geometric_atlas.json.gz','research/proofs/FIRST_I_DIAGONAL_INTRINSIC_PARENT_RATIO_ATLAS.tex'];out={'status':'ORIGINAL_MINUS_I_PARENT_NONEMPTY_EXPLICIT_INCIDENCE_OPEN_HAS_PZERO_NO_TARGET_AS','base':'n!=-1,0,1,3;s(s2-4)R!=0;R=n4-n3-n2-n+2s4-12s2+16;e=(1,b,c,0);kappa=-i;DeltaL5*DeltaM7!=0;nil v=(0,s-2,0,1).','fresh_original_Q15_J_positive_closure':q,'Q_J_transform_has_constant_denominator1_allclosed':True,'fresh_whole_original_J_descent':d,'fresh_actual_C_frame':f,'fresh_parent_CG_source':p,'fresh_six_e_linear_original_parent_syzygies':l,'fresh_CSS_times_S_original216_zero_coefficients':checks,'all_actual_endpoint_pole_factors':fac,'explicit_actual_selected_minors':{'L5':{'rows':lr,'columns':lc},'M7':{'rows':mr,'columns':mc},'proper_finite_nonemptiness_witness':{'p':P0,'n':2,'s':3,'e':[1,3,5,0],'kappa':'-i','L5_det_mod_p':ld,'M7_det_mod_p':md,'all_actual_endpoint_denominators_checked_unit':True}},'positive_geometric_proof':'On the stated actual minor open,ML=0,rankL>=5,rankM>=7 implyrankL=5,rankM=7 andkerM=imageL. Every original parent phase vector liesinimageL.The fresh216coefficientidentities giveCSS*S_v(e)=0 there.S_v(e)!=0 because its original symmetric derivative haskernelkv ande0=1,v0=0.ThusCSSsingular andP=0.No originalmainPunit targetAS can lieinthis open.','no_finite_to_charzero_zero_inference':'Fp is usedonly toprove the two actual rational minors nonzero incharacteristiczero,with every denominator a checkedunit.Allzeroidentities are fresh exactQQ(i)(n,s).','limits':['This excludes only the explicitly stated nonempty -i parent-incidence open.Residual minorzeros,Rzero,n0/n1,otherprojectivee charts andotherkappa remainOPEN.','No allclosedkappa=-i exclusion,no universal kappa=i claim,no fullcandidateexhaustion or completeAS4 claim.'],'pinned_inputs':{a:hashlib.sha256((ROOT/a).read_bytes()).hexdigest()for a in pins},'verification_native_max_degree':K.max_degrees,'verification_native_products':K.multiplications};signal.alarm(0);assert time.monotonic()-st<600;print('PASS original -i parent explicit nonempty open Pzero exclusion','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'minus_i original parent incidence open certificate mismatch'
