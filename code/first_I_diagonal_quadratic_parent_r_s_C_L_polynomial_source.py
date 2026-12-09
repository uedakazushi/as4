"""Actual C and all original ThreeL components, phasewise base-unit scaling."""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_source.json'));basis=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_polynomial_seven_source.json'));assert basis['all_closed_inherited_kernel_covered_without_extra_gates'];K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;n=(3+r*r*s)/(1-r*r*s);t=2*(1+s)/(1-s)
 def dec(c):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 def elem(p):return K(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one))
 B=[[dec(c)for c in row]for row in basis['actual_basis_B']];R=[[dec(c)for c in row]for row in basis['actual_leftinverse_R']];Cb=[[[dec(c)for c in row]for row in cb]for cb in src['actual_C_basis']];T=[[[dec(c)for c in pair]for pair in row]for row in src['actual_global_phase_T_even_y_odd']]
 CC=[[[sum((cb[a][b]*B[j][h]for j,cb in enumerate(Cb)if cb[a][b]and B[j][h]),z)for h in range(7)]for b in range(12)]for a in range(12)]
 raw=[[[sum((T[i][j][part]*B[j][h]for j in range(12)if T[i][j][part]and B[j][h]),z)for part in range(2)]for h in range(7)]for i in range(12)]
 data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def scalar(text):return sum((K(c)*n**int(m[0]+m[1])*t**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),z)
 L=[[[sum((scalar(text)*raw[j][h][part]for j,text in enumerate(row)),z)for part in range(2)]for h in range(7)]for row in data['linear_rows']]
 labels=[];targets=[]
 for j,row in enumerate(L):
  for part in range(2):
   for gauss in ['real','imag']:
    line=[K(GaussianMultivariateFraction(K.native,getattr(c[part],gauss),K.native.polynomial_zero,c[part].den))for c in row]
    if any(line):labels.append([j,'even'if part==0 else'y_odd',gauss]);targets.append(line)
 assert labels==[[j,part,'real']for j in range(3)for part in ['even','y_odd']]
 assert all(targets[4][h]==targets[0][h]/2 and targets[5][h]==-targets[1][h]/2 and 3*targets[2][h]+n*targets[0][h]==0 for h in range(7))
 selected=[targets[0],targets[1],[3*targets[3][h]+n*targets[1][h]for h in range(7)]]
 assert all(targets[1][h]==-targets[0][h]/(r*s)for h in range(7));L0norm=1-1/(r*r*s);assert L0norm==(r*r*s-1)/(r*r*s)
 factors=lambda p:[(str(f/f.leading_coefficient()),int(e))for f,e in p.factor()[1]];units={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 1','r^2*s + 3'};scales=[];scale_records=[]
 # Do not inflate C columns by the separate L-row denominators.
 allrows=[co for rr in CC for co in rr]
 for h in range(7):
  D=K.context.constant(1)
  for row in allrows:c=row[h];assert not c.imag;D=D*(c.den//D.gcd(c.den))
  g=K.context.constant(0)
  for row in allrows:c=row[h];g=g.gcd(c.real*(D//c.den))
  removed=K.context.constant(1)
  for f,e in g.factor()[1]:
   if str(f/f.leading_coefficient())in units:removed*=f**int(e)
  scale=elem(D)/elem(removed);rec=[factors(scale.real),factors(scale.den)];assert{f for rr in rec for f,e in rr}<=units;scales.append(scale);scale_records.append(rec)
 CP=[[[c*scales[h]for h,c in enumerate(co)]for co in rr]for rr in CC];LP0=[[c*scales[h]for h,c in enumerate(row)]for row in selected];BP=[[c*scales[h]for h,c in enumerate(row)]for row in B];RP=[[c/scales[h]for c in row]for h,row in enumerate(R)];LP=[];Lscales=[]
 for row in LP0:
  D=K.context.constant(1)
  for c in row:D=D*(c.den//D.gcd(c.den))
  gg=K.context.constant(0)
  for c in row:gg=gg.gcd(c.real*(D//c.den))
  removed=K.context.constant(1)
  for f,e in gg.factor()[1]:
   if str(f/f.leading_coefficient())in units:removed*=f**int(e)
  scale=elem(D)/elem(removed);assert{f for pp in [scale.real,scale.den]for f,e in factors(pp)}<=units
  Lscales.append(scale);LP.append([c*scale for c in row])
 assert all(not c.imag and c.den==K.native.polynomial_one for row in [co for rr in CP for co in rr]+LP for c in row)
 assert all(sum((RP[i][j]*BP[j][h]for j in range(12)),z)==int(i==h)for i,h in itertools.product(range(7),repeat=2))
 out={'status':'EXACT_GLOBAL_RS_QUADRATIC_PARENT_ALL_SEVEN_POLYNOMIAL_C_AND_ALL_ORIGINAL_THREEL_COMPONENTS','parameters':['r','s'],'actual_phase_unit_scales':list(map(encode,scales)),'actual_phase_unit_scale_factors':scale_records,'actual_scaled_basis_B':[[encode(c)for c in row]for row in BP],'actual_scaled_leftinverse_R':[[encode(c)for c in row]for row in RP],'all49_scaled_leftinverse_coefficients_exact_identity':True,'actual_polynomial_C':[[[encode(c)for c in co]for co in rr]for rr in CP],'actual_original_L_component_labels':labels,'actual_original_all_L_components_unscaled':[[encode(c)for c in row]for row in targets],'actual_selected_preconditioned_E_O_M_labels':['L0_even','L0_y_odd','3L1_y_odd+nL0_y_odd'],'actual_selected_L_row_unit_scales':list(map(encode,Lscales)),'actual_polynomial_original_L_components':[[encode(c)for c in row]for row in LP],'all21_E_O_M_relations_to_original_six_L_components_exact':True,'all7_raw_L0_y_odd_equals_minus_even_over_rs_coefficients_exact':True,'original_L0_even_y_multiplier_norm':encode(L0norm),'original_ThreeL_zero_iff_selected_E_M_zero_on_all_regular_closed_points':True,'no_separate_component_vanishing_assumed':True,'C_column_rdegrees':[max(int(co[h].real.degrees()[0])for rr in CP for co in rr)for h in range(7)],'L_rdegrees':[max(int(c.real.degrees()[0])for c in row)for row in LP],'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_C_L_polynomial_source.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);print(out['status'],'labels',out['actual_selected_preconditioned_E_O_M_labels'],'scales',scale_records,'C_rdegrees',out['C_column_rdegrees'],'L_rdegrees',out['L_rdegrees'],'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
