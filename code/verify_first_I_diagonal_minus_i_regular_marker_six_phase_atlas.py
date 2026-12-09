#!/usr/bin/env python3
"""Global regular marker GL4 and allclosed original six-phase parent atlas.

Only source recognition, no AS admission or P exclusion on remaining3.
All three actual parent-rank minor curves are closed with univariate
Gaussian norms and QQ Bezout. Existing bounds unchanged.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_full_original_J_descent import construct
from first_I_diagonal_full_original_C_coefficient_frame import run as frame
from first_I_diagonal_minus_i_parent_marker_regular_source import run as marker
from first_I_diagonal_minus_i_marker_parent_kernel import run as kernel
from first_I_diagonal_minus_i_marker_tensor_frame import run as tensor
from first_I_diagonal_minus_i_marker_tensor_projection import run as projection
from first_I_diagonal_minus_i_marker_source_rank_poles import run as poles
from first_I_diagonal_minus_i_marker_rank_pole_curves import run as curve
from first_I_diagonal_minus_i_marker_unsplit_eightQ import run as originalQ
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));d=construct();f=frame();un=marker('universal');reports={};total=d['native_products']+f['native_products']+un['native_products']
 for br in['linear','quadratic']:
  a=marker(br);b=kernel(br);c=tensor(br);rr=projection(br);po=poles(br);q=originalQ(br);total+=a['native_products']+b['native_products']+c['native_products']+rr['native_products']+po['scalar_products']+q['native_products'];reports[br]={'regular_marker_source':a,'generic_parent_kernel':b,'actual_both_nil_tensor_frame':c,'global_actual_tensor_projection':rr,'actual_rank_minor_and_endpoint_poles':po,'actual_original_unsplit_eight_Q':q}
 rankcurves={}
 for label in['F1','F2plus','F2minus','F3']:
  r=curve(label);rankcurves[label]=r;total+=r['scalar_products']
 signal.alarm(120);K=Field(*sp.symbols('n h u'));z,o=K.zero,K.one
 def dec(q,B=K):
  p=lambda a:B.context.from_dict({tuple(m):fmpq(v)for m,v in a});return B(GaussianMultivariateFraction(B.native,p(q['real']),p(q['imag']),p(q['den'])))
 xi=dec(un['xi']);H=[[dec(q)for q in row]for row in un['actual_original_dual_GL4']];HN=[[dec(q)for q in row]for row in un['actual_descended_dual_GL4']]
 def inverse(A,det):
  inv=[[z]*4 for j in range(4)]
  for i,j in itertools.product(range(4),repeat=2):
   rows=[k for k in range(4)if k!=j];cols=[k for k in range(4)if k!=i];co=z
   for pp in itertools.permutations(range(3)):
    v=K((-1)**(i+j+sum(pp[a]>pp[b]for a in range(3)for b in range(a+1,3))))
    for a,b in enumerate(pp):v*=A[rows[a]][cols[b]]
    co+=v
   inv[i][j]=co/det
  assert all(sum((A[i][a]*inv[a][j]for a in range(4)),z)==int(i==j)and sum((inv[i][a]*A[a][j]for a in range(4)),z)==int(i==j)for i,j in itertools.product(range(4),repeat=2));return inv
 HI=inverse(H,xi);HNI=inverse(HN,-4/xi);total+=K.multiplications
 allowed={'linear':{'n','n - 1','n + 1','n - 3','u','u - 1','u + 1','u^2 + 1'},'quadratic':{'h','h - 1','h + 1','h^2 + h + 1','h^2 + 1','u','u - 1','u + 1','u^2 + 1'}};endpoint_audits={}
 for br,r in reports.items():
  B=Field(*sp.symbols(' '.join(r['regular_marker_source']['parameters'])));zero,one=B.zero,B.one;C=B.context;D=C.constant(1)
  def walk(v):
   nonlocal D
   if isinstance(v,dict):
    if set(v)=={'real','imag','den'}:
     q=C.from_dict({tuple(m):fmpq(v)for m,v in v['den']});D=D*(q//D.gcd(q));assert all(a<=24000 for a in D.degrees())and len(D.to_dict())<=100000;assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in D.to_dict().values())
    else:
     for a in v.values():walk(a)
   elif isinstance(v,list):
    for a in v:walk(a)
  for key in['regular_marker_source','actual_both_nil_tensor_frame','global_actual_tensor_projection','actual_original_unsplit_eight_Q']:walk(r[key])
  fs=[(str(q/q.leading_coefficient()),int(e))for q,e in D.factor()[1]];assert all(q in allowed[br]for q,e in fs);endpoint_audits[br]=fs;po=r['actual_rank_minor_and_endpoint_poles'];num={q for q,e in po['actual_minor_numerator_factors']};den={q for q,e in po['actual_minor_denominator_factors']};assert den<=allowed[br]
  if br=='linear':assert num<=allowed[br]
  else:assert num<=allowed[br]|{'h*u^2 + 1','h^2*u^2 + 1','h^3*u^2 + 1'}and{'h*u^2 + 1','h^2*u^2 + 1','h^3*u^2 + 1'}<=num
  F=[[dec(q,B)for q in row]for row in r['regular_marker_source']['actual_descended_frame']];s=dec(r['regular_marker_source']['t'],B)
  for sign in[1,-1]:
   v=[zero,s-2,zero,B(sign)];assert all(not sum((v[a]*v[b]*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)),zero)for j in range(12))
  assert r['global_actual_tensor_projection']['all36_actual_projection_times_B_entries_exact_identity'];assert r['actual_both_nil_tensor_frame']['all72_original_parent_kernel_components_exact_zero'];assert len(r['actual_original_unsplit_eight_Q']['Q'])==8;total+=B.multiplications
 curve_base_audits={}
 for label,r in rankcurves.items():
  B=ScalarField(sp.Symbol('z'));h,u=dec(r['h'],B),dec(r['u'],B);unit_functions=[h,u,h-1,h+1,h*h+h+1,h*h+1,u-1,u+1,u*u+1];U=fmpq_poly(list(map(fmpq,r['allowed_unit_polynomial'])));W=fmpq_poly([1])
  def pp(q):
   dd={int(m[0]):v for m,v in q.to_dict().items()};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
  for c in unit_functions:
   N=c.norm();assert N and not N.imag;num=pp(N.real);sf=num//num.gcd(num.derivative());W=W*(sf//W.gcd(sf))
  usf=U//U.gcd(U.derivative());assert(usf//usf.gcd(W)).degree()<=0;Ns=[fmpq_poly(list(map(fmpq,v['actual_Gaussian_norm_numerator'])))for v in r['actual_compressed_minor_norms']];bz=[fmpq_poly(list(map(fmpq,v)))for v in r['QQ_Bezout_coefficients']];G=fmpq_poly(list(map(fmpq,r['QQ_norm_numerator_gcd'])));assert sum((a*b for a,b in zip(bz,Ns)),fmpq_poly([0]))==G;sf=G//G.gcd(G.derivative());assert(sf//sf.gcd(U)).degree()<=0;curve_base_audits[label]={'U_squarefree_support_divides_actual_source_base_unit_norm_support':True,'all_actual_compressed_minor_QQ_Bezout_coefficients_freshly_remultiplied':True,'gcd_root_support_excluded_by_original_base':True};total+=B.multiplications
 assert total<1000000;old='certificates/first_I_diagonal_minus_i_Bpoint_all_closed_original_target_AS_exclusion.json.gz';prior=archive(old)
 for a,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/a).read_bytes()).hexdigest()==sha,a
 pins=['code/first_I_diagonal_minus_i_parent_marker_regular_source.py','code/first_I_diagonal_minus_i_marker_parent_kernel.py','code/first_I_diagonal_minus_i_marker_tensor_frame.py','code/first_I_diagonal_minus_i_marker_tensor_projection.py','code/first_I_diagonal_minus_i_marker_source_rank_poles.py','code/first_I_diagonal_minus_i_marker_rank_pole_curves.py','code/first_I_diagonal_minus_i_marker_unsplit_eightQ.py','code/first_I_diagonal_full_original_J_descent.py','code/first_I_diagonal_full_original_C_coefficient_frame.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_primitive_tower_rows.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json',old,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_BPOINT_ALL_CLOSED_AS_EXCLUSION.tex'];out={'status':'ENTIRE_REMAINING_MINUS_I_PARENT_MARKER_COVER_HAS_REGULAR_ACTUAL_GL4_AND_ALL_CLOSED_TRIVIAL_SIX_PHASE_ORIGINAL_LINEAR_SOURCE','base':'n!=-1,0,1,3;t(t2-4)unit;sourceNakayama+i,kappa=-i;t=u+1/u;marker(h-1)(h2-(n-1)h+1)=0.','fresh_full_original_J_descent':d,'fresh_actual_C_frame':f,'fresh_universal_marker_GL4_and_projective_inverse_identities':un,'actual_original_generator_change_columns_H_inverse':[[encode(q)for q in row]for row in HI],'actual_descended_generator_change_columns_HN_inverse':[[encode(q)for q in row]for row in HNI],'all64_actual_dual_generator_inverse_coefficients_exact_identity':True,'fresh_two_global_marker_component_sources':reports,'all_actual_source_generator_P_Q_endpoint_pole_factors':endpoint_audits,'fresh_rank_curve_closed_covers':rankcurves,'rank_curve_original_base_unit_audits':curve_base_audits,'global_parent_marker_recognition':'Thepreviousetale3oppositeparents equaltheglobalmarkercoverh=1orh2-(n-1)h+1=0intheactualoriginaldualcoordinatesv+=(0,1,-1/u,0),e_h=(hu,0,-h2u-1/(hu),1).Theactualdualrows(v+,v-,e_h,a)havedetxi=u-1/u.TheactualdescendedparenthasA=hu+1,B=-2(h3u2+1)/(h(u+1)),C=(hu-1)/xi,andA-xi*C=2;inverseh=(A+xi*C)/(u(A-xi*C)).Theuniversalhomogeneouscubicequals8u(u+1)/xi*(h-1)*(h2-(n-1)h+1).','closed_six_phase_coverage_logic':'Theactualsix-tensorphaseBhasglobalregularentriesandtheactualcoefficientprojectionRhasRB=I6,soBhasrank6atallclosedmarkerpoints.MB=0givesrankM<=6.Thelinearcomponentactual6minorisaunitonthewholebase.Thequadraticcomponentactual6minorhasonlyallowedunitfactorsandFi=h^i*u2+1(i=1,2,3).OntheseFi,thefour explicitunivariateparametrizationsandactualRMC6detnorm/QQBezoutcoversgiveclosedrankM>=6withoutaddinganyparameterexclusion.ThuskerM=imageBexactlyatallclosedpoints.Nointermediatepivotpoleorsourceminorcurveislost.','closed_source_use':'Everyremainingminus-i originaltargetAS isrepresentedbyoneoftheseactualregularGL4framesandsixphasevectors,andobeyseachnewlygeneratedunsplitoriginal8QbesidestheoriginalPunit/rankconditions.','limits':['This is full linear-parent-source recognition on the stated marker base,not AS sufficiency or original Q/Pf scheme equality.','P membership/exclusion or AS admission on these remaining3positions remainsOPEN;finite rank/membership samples are not a proof.','n0/n1,otherkappa,fullsourceexhaustion,otherforms andcompleteAS4remainOPEN.'],'aggregate_native_scalar_products':total,'actual_generator_inverse_native_max_degree':K.max_degrees,'pinned_inputs':{a:hashlib.sha256((ROOT/a).read_bytes()).hexdigest()for a in pins}};signal.alarm(0);assert time.monotonic()-st<600;print('PASS global regular marker GL4 and allclosed original six-phase source','seconds',time.monotonic()-st,'aggregate_products',total,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'global marker allclosed sixphase source certificate mismatch'
