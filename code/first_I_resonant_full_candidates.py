"""Full rank4 candidate algebras for all three marked roots on G.

Retains nilpotents and zero divisors. No nonzero element is assumed a unit;
P and s must have nonzero recursive norm, including at the n7 special fiber.
"""
from pathlib import Path
import json,sys,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm


def verify_full_models(root):
 st=time.monotonic();hs=S.Symbol('h');base=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(base,2);h=K(base(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;u=h**3;v=4*u+3+2*r*(u-1);x=(1+v-u)/h;y=v/h**2;roots=[h,alpha*h,delta/h**2];data=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
 def scalar(c,F):return F(int(c.numerator))/int(c.denominator)
 def coefficient_split(ss,H):
  out={(2,0):K.zero,(1,0):K.zero,(0,2):K.zero,(0,0):K.zero}
  for(es,ef,eh,ey,et),co in fmpq_mpoly(ss,qc).to_dict().items():
   if et:continue
   out[(int(es),int(ef))]+=scalar(co,K)*H**int(eh)*y**int(ey)
  return[out[e]for e in [(2,0),(1,0),(0,2),(0,0)]]
 def encode(value):
  if isinstance(value,GaussianMultivariateFraction):return{'real':str(value.real),'imag':str(value.imag),'den':str(value.den)}
  return[encode(value.a),encode(value.b)]
 def check_regular(value):
  if isinstance(value,GaussianMultivariateFraction):assert value.den(1);return
  check_regular(value.a);check_regular(value.b)
 def sample_base(value):
  assert isinstance(value,GaussianMultivariateFraction);den=value.den(1);assert den;return value.real(1)/den,value.imag(1)/den
 def is_nonzero_at1(value):return any(sample_base(value))
 records=[]
 assert all(full_norm(a-b) and is_nonzero_at1(full_norm(a-b)) for a,b in itertools.combinations(roots,2))
 for root_index,H in enumerate(roots):
  (a1,b1,c1,d1),(a2,b2,c2,d2)=[coefficient_split(ss,H)for ss in data['quadrics']];assert not d2;A=a1*c2-a2*c1;B=b1*c2-b2*c1;C=d1*c2;assert A;discriminant=B*B-4*A*C;assert full_norm(discriminant)
  Et=IteratedQuadraticAlgebra(K,discriminant);ss=(-Et(B)+Et.generator)/(2*Et(A));square_f=((Et(a2)*Et(b1)-Et(a1)*Et(b2))*ss+Et(a2)*Et(d1))/Et(A);F=IteratedQuadraticAlgebra(Et,square_f);s=F(ss);f=F.generator;Z=F.zero;O=F.one;HH,XX,YY=F(H),F(x),F(y)
  assert not(F(a1)*s*s+F(b1)*s+F(c1)*f*f+F(d1));assert not(F(a2)*s*s+F(b2)*s+F(c2)*f*f)
  @functools.cache
  def constant(a,b):return F(a)/b
  def evaluator(names,values):
   context=fmpq_mpoly_ctx.get(tuple(names));powers={}
   def power(j,e):
    key=(j,int(e))
    if key not in powers:powers[key]=values[j]**int(e)
    return powers[key]
   def evaluate(text):
    out=Z
    for ex,co in fmpq_mpoly(text,context).to_dict().items():
     if any(e and not values[j]for j,e in enumerate(ex)):continue
     term=constant(int(co.numerator),int(co.denominator))
     for j,e in enumerate(ex):
      if e:term*=power(j,e)
     out+=term
    return out
   return evaluate
  ev=evaluator(['hh','v4','v5','x','y','t'],[HH,s,f,XX,YY,Z]);den=ev(data['auxiliary_denominator']);assert full_norm(den);uu,g,j=[ev(text)/den for text in data['auxiliary_numerators']];V=[Z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=O;V[1]=2*HH*((YY-2*HH)*s+uu);V[3]=(YY-2*HH)*s-2*uu;V[6]=-uu;V[8]=HH*uu;pc=evaluator(['x','y','t'],[XX,YY,Z])
  for index,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
   coefficients=[pc(q)for q in row];assert full_norm(coefficients[index]);V[index]=-sum((coefficients[k]*V[k]for k in range(12)if k!=index),Z)/coefficients[index]
  for row in data['linear_rows']:assert not sum((pc(q)*a for q,a in zip(row,V)),Z)
  Cmat=[[Z]*12 for i in range(12)]
  for row,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
   Cmat[i][j]=sum((pc(q)*a for q,a in zip(row,V)if q!='0'),Z);Cmat[j][i]=-Cmat[i][j]
  @functools.cache
  def pf(ix):
   if not ix:return O
   return sum(((-1 if j%2==0 else 1)*Cmat[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
  P=pf(tuple(range(6)));pn=full_norm(P);sn=full_norm(s);assert pn and sn
  for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j)),('FULL_NIL_MODEL_BORDER_PFAFFIAN_REJECTED',root_index,i,j)
  quadric_input=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());quadric_eval=evaluator(['v'+str(i)for i in range(12)]+['x','y','t'],V+[XX,YY,Z])
  for text in quadric_input['known_six_quadrics']+[rec['quadric']for rec in quadric_input['records']]+[quadric_input['reflected_quadric']]:assert not quadric_eval(text),('FULL_NIL_MODEL_ORIGINAL_Q15_REJECTED',root_index)
  for gaussian_sign in [1,-1]:
   imaginary=F(S.I)*gaussian_sign;half=O/2;frame=[[Z]*12 for i in range(16)];symmetric=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,XX),(2,YY/2),(8,YY/2)]]
   for column,entries in enumerate(symmetric):
    for row,co in entries:frame[row][column]=co
   for column,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][column]=imaginary;frame[4*j+i][column]=-imaginary
   left=[[sum((frame[i][j]*Cmat[j][k]for j in range(12)if frame[i][j]and Cmat[j][k]),Z)for k in range(12)]for i in range(16)];tensor=[sum((left[i][k]*frame[j][k]for k in range(12)if left[i][k]and frame[j][k]),Z)for i in range(16)for j in range(16)]
   for a,b,c,d in itertools.product(range(4),repeat=4):assert tensor[64*b+16*c+4*d+a]==imaginary*tensor[64*a+16*b+4*c+d],('FULL_NIL_MODEL_TWISTED_CYCLIC_REJECTED',root_index,gaussian_sign,a,b,c,d)
  assert -(V[3]-YY*V[4]-2*V[6])/(2*V[4])==HH
  for value in [Et.square,F.square,P,s,den]+V:check_regular(value)
  assert is_nonzero_at1(pn)and is_nonzero_at1(sn)and is_nonzero_at1(full_norm(A))and is_nonzero_at1(full_norm(discriminant))
  square_norm=full_norm(square_f);assert square_f
  if root_index in [0,1]:assert not square_norm;geometric=3;doubles=1;nil_status='one dual-number component and two geometric reduced points'
  else:assert square_norm;geometric=4;doubles=0;nil_status='finite etale rank4'
  rec={'root_index':root_index,'marked_root_formula':['h','alpha*h','delta/h^2'][root_index],'monic_s_quadratic_discriminant':encode(discriminant),'f_square_in_full_rank2_s_algebra':encode(square_f),'full_rank4_candidate_algebra':True,'all_original_three_L_zero':True,'all15_original_border_Pfaffians_zero_in_full_nonreduced_algebra':True,'all15_original_necessary_quadrics_zero_in_full_nonreduced_algebra':True,'both256_original_twisted_cyclic_tensors_verified_in_full_rank4_algebra':True,'P_recursive_norm':encode(pn),'s_recursive_norm':encode(sn),'all_structure_coefficients_and12V_P_regular_at_h1':True,'P_s_A_s_discriminant_norms_nonzero_in_full_n7_fiber':True,'h_recovery_identity_in_entire_rank4_algebra':True,'f_square_nonzero_but_norm_zero':not bool(square_norm),'generic_geometric_points':geometric,'generic_dual_number_points':doubles,'generic_local_structure':nil_status,'V':[encode(a)for a in V]};records.append(rec);print('PASS_FULL_NIL_RANK4_ORIGINAL_CANDIDATE_MODEL',root_index,'geom',geometric,'double',doubles,time.monotonic()-st,flush=True)
 assert sum(a['generic_geometric_points']for a in records)==10 and sum(a['generic_dual_number_points']for a in records)==2
 report={'status':'PASS_ALL_THREE_FULL_RANK4_RESONANT_ORIGINAL_MODELS_LENGTH12_GEOMETRIC10_TWO_DOUBLE_AND_REGULAR_PUNIT_N7_FIBERS','models':records,'total_rank':12,'total_generic_geometric_points':10,'two_double_points_dual_numbers':True,'positive_upper24_certificate_is_a_separate_component':True,'candidate_exhaustion_and_AS_use_written_global_argument':True,'seconds':time.monotonic()-st}
 return report
