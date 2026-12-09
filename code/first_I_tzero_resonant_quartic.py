"""Original candidates on the eigenvalue-ratio3+2sqrt2 coefficient quartic.

The algebraic checks here establish candidate and specialization identities.
The accompanying proof supplies the generic Koszul argument; this helper
does not assert AS sufficiency at every closed coefficient.
"""
from pathlib import Path
import functools,itertools,json,time
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField

def build_candidate(root,K,h,r):
 data=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());Z=K.zero;O=K.one;u=h**3;v=4*u+3+2*r*(u-1);y=v/h**2;x=(1+v-u)/h;t=Z;s=4*u/((64+44*r)*u*u+4*u+20*r-28);f=Z
 @functools.cache
 def constant(a,b):return K(a)/b
 def evaluator(names,values):
  context=fmpq_mpoly_ctx.get(tuple(names));powers={}
  def power(j,e):
   key=(j,int(e))
   if key not in powers:powers[key]=values[j]**int(e)
   return powers[key]
  def evaluate(ss):
   out=Z
   for ex,c in fmpq_mpoly(ss,context).to_dict().items():
    if any(e and not values[j]for j,e in enumerate(ex)):continue
    term=constant(int(c.numerator),int(c.denominator))
    for j,e in enumerate(ex):
     if e:term*=power(j,e)
    out+=term
   return out
  return evaluate
 aux=evaluator(['hh','v4','v5','x','y','t'],[h,s,f,x,y,t]);den=aux(data['auxiliary_denominator']);assert den;uu,g,j=[aux(q)/den for q in data['auxiliary_numerators']];assert not g and not j
 V=[Z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=O;V[1]=2*h*((y-2*h)*s+uu);V[3]=(y-2*h)*s-2*uu;V[6]=-uu;V[8]=h*uu;pc=evaluator(['x','y','t'],[x,y,t])
 for index,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
  co=[pc(q)for q in row];assert co[index];V[index]=-sum((co[k]*V[k]for k in range(12)if k!=index),Z)/co[index]
 assert all(not V[i]for i in [0,2,5,7,9,10])
 for row in data['linear_rows']:assert not sum((pc(q)*v for q,v in zip(row,V)),Z)
 qeval=evaluator(['v4','v5','hh','y','t'],[s,f,h,y,t])
 for q in data['quadrics']:assert not qeval(q)
 C=[[Z]*12 for i in range(12)]
 for row,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((pc(q)*v for q,v in zip(row,V)if q!='0'),Z);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return O
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
 P=pf(tuple(range(6)));assert P
 for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j)),('BORDER_PFAFFIAN_REJECTED',i,j)
 recovered_h=-(V[3]-y*V[4]+2*t*V[5]-2*V[6])/(2*V[4]);assert recovered_h==h
 return {'x':x,'y':y,'t':t,'V':V,'C':C,'P':P,'recovered_h':recovered_h,'auxiliary_denominator':den}

def original_tensors(model,K):
 Z=K.zero;O=K.one;x,y,t=[model[name]for name in ['x','y','t']];C=model['C'];half=O/2;out=[]
 for sign in [1,-1]:
  im=K(K.base(S.I))*sign;L=[[Z]*12 for i in range(16)]
  symmetric=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]]
  for col,entries in enumerate(symmetric):
   for row,c in entries:L[row][col]=c
  for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):L[4*i+j][col]=im;L[4*j+i][col]=-im
  LC=[[sum((L[i][j]*C[j][k]for j in range(12)if L[i][j]and C[j][k]),Z)for k in range(12)]for i in range(16)]
  tensor=[sum((LC[i][k]*L[j][k]for k in range(12)if LC[i][k]and L[j][k]),Z)for i in range(16)for j in range(16)]
  for a,b,c,d in itertools.product(range(4),repeat=4):assert tensor[64*b+16*c+4*d+a]==im*tensor[64*a+16*b+4*c+d]
  eigenvalues={(-1)**sum(i in [1,3]for i in [a,b,c,d])for a,b,c,d in itertools.product(range(4),repeat=4)if tensor[64*a+16*b+4*c+d]};assert len(eigenvalues)==1
  out.append({'sign':sign,'tensor':tensor,'relation_frame':[[LC[i][j]for j in range(6)]for i in range(16)],'g_top_tensor_eigenvalue':eigenvalues.pop()})
 return out

def verify_geometry(model,K,h,r,jacobian_literal):
 x,y=S.symbols('x y');G=8*x**3-x*x*y*y-70*x*y+8*y**3+343;J=S.groebner([G,S.diff(G,x),S.diff(G,y)],x,y,domain=S.QQ);assert list(J)==[x-y*y/7,y**3-343];assert S.det(S.hessian(G,(x,y))).subs({x:7,y:7})==-14112
 X,Y,Z=S.symbols('X Y Z');hom=-X*X*Y*Y+8*X**3*Z+8*Y**3*Z-70*X*Y*Z*Z+343*Z**4;assert hom.subs(Z,1)==G.subs({x:X,y:Y});assert S.diff(hom,Z).subs({X:1,Y:0,Z:0})==S.diff(hom,Z).subs({X:0,Y:1,Z:0})==8
 pc=fmpq_mpoly_ctx.get(('x','y'));px,py=pc.gens();gens=[8*px**3-px*px*py*py-70*px*py+8*py**3+343,24*px*px-2*px*py*py-70*py,24*py*py-2*px*px*py-70*px];targets=[px-py*py/7,py**3-343];zero=pc.constant(0)
 assert [fmpq_mpoly(q,pc)for q in jacobian_literal['original_generators']]==gens and[fmpq_mpoly(q,pc)for q in jacobian_literal['singular_point_generators']]==targets
 assert len(jacobian_literal['forward_memberships'])==2 and len(jacobian_literal['reverse_memberships'])==3
 for target,record in zip(targets,jacobian_literal['forward_memberships']):
  coefficients=[fmpq_mpoly(q,pc)for q in record['multipliers_against_G_Gx_Gy']];assert len(coefficients)==3 and sum((a*g for a,g in zip(coefficients,gens)),zero)==target
 for source,record in zip(gens,jacobian_literal['reverse_memberships']):
  coefficients=[fmpq_mpoly(q,pc)for q in record['multipliers_against_x_minus_y2_over7_and_y3_minus343']];assert len(coefficients)==2 and sum((a*g for a,g in zip(coefficients,targets)),zero)==source
 xx,yy=model['x'],model['y'];alpha=3+2*r;delta=3-2*r;assert alpha*delta==K.one;roots=[h,alpha*h,delta/h**2];assert sum(roots,K.zero)==yy and sum((a*b for a,b in itertools.combinations(roots,2)),K.zero)==xx
 assert not(8*xx**3-xx*xx*yy*yy-70*xx*yy+8*yy**3+343);den=8*xx*xx-xx*yy*yy-7*yy;assert den and(1+delta)*(7*xx-yy*yy)/den==h
 return {'G':'8*x^3-x^2*y^2-70*x*y+8*y^3+343','parameterization':{'x':'alpha*h^2+(1+delta)/h','y':'(1+alpha)*h+delta/h^2'},'cubic_roots':['h','alpha*h','delta/h^2'],'birational_inverse':'h=(1+delta)*(7*x-y^2)/(8*x^2-x*y^2-7*y)','affine_singular_ideal_reduced_Groebner_basis':[str(q)for q in J],'Jacobian_ideal_forward_and_reverse_QQ_polynomial_memberships_verified':[2,3],'three_ordinary_nodes':'(7*zeta,7*zeta^2),zeta^3=1','Hessian_determinant_at_7_7':-14112,'two_infinite_points_smooth':True,'basepoint_free_degree4_P1_map_and_inverse_verified':True}

def verify(root,literal):
 st=time.monotonic();hs=S.Symbol('h');base=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(base,2);h=K(base(hs));r=K.generator;models=[];records=[];rc=fmpq_mpoly_ctx.get(('r',));rr=rc.gens()[0]
 def encode_base(q):return {'real_numerator':str(q.real),'imaginary_numerator':str(q.imag),'denominator':str(q.den)}
 def encode(q):return {'a':encode_base(q.a),'b':encode_base(q.b)}
 def at1(q):
  def scalar(a):
   assert not a.imag;den=a.den(1);assert den;return a.real(1)/den
  return rc.constant(scalar(q.a))+rr*scalar(q.b)
 def literal_value(ss,sign):return fmpq_mpoly(ss,rc).compose(sign*rr)
 support_minor=None
 for sign in [1,-1]:
  model=build_candidate(root,K,h,sign*r);sample=build_candidate(root,K,K.one,sign*r);tensors=original_tensors(model,K)
  assert model['x']and model['y']and sample['x']==sample['y']==7
  for v,closed,ss in zip(model['V'],sample['V'],literal['n7_sample']['V']):assert at1(v)==at1(closed)==literal_value(ss,sign)
  assert at1(model['P'])==at1(sample['P'])==literal_value(literal['n7_sample']['original_P'],sign)
  assert at1(model['auxiliary_denominator'])==at1(sample['auxiliary_denominator'])and at1(sample['P'])
  if sign==1:
   from flint import nmod_mat
   prime=1009;imod=next(i for i in range(1,prime)if(i*i+1)%prime==0);rmod=next(i for i in range(1,prime)if(i*i-2)%prime==0);sample_tensor=original_tensors(sample,K)[0]['tensor']
   def qm(co):return int(co.numerator)*pow(int(co.denominator),-1,prime)%prime
   def value_base(q):
    den=qm(q.den(1));assert den;return(qm(q.real(1))+imod*qm(q.imag(1)))*pow(den,-1,prime)%prime
   def value(q):return(value_base(q.a)+rmod*value_base(q.b))%prime
   matrix=[[value(sample_tensor[64*i+j])for j in range(64)]for i in range(4)];reduced=[row[:]for row in matrix];columns=[];rank=0
   for column in range(64):
    row=next((j for j in range(rank,4)if reduced[j][column]),None)
    if row is None:continue
    reduced[rank],reduced[row]=reduced[row],reduced[rank];iv=pow(reduced[rank][column],-1,prime);reduced[rank]=[q*iv%prime for q in reduced[rank]]
    for j in range(4):
     if j!=rank:
      co=reduced[j][column];reduced[j]=[(a-co*b)%prime for a,b in zip(reduced[j],reduced[rank])]
    columns.append(column);rank+=1
    if rank==4:break
   assert rank==4;det=int(nmod_mat([[row[j]for j in columns]for row in matrix],prime).det());assert det;support_minor={'prime':prime,'i_embedding':imod,'sqrt2_embedding':rmod,'first_flattening_rows':list(range(4)),'triple_word_column_indices':columns,'determinant':det,'characteristic_zero_rank4_lower_bound_at_n7_sample':True}
  records.append({'sqrt2_sign':sign,'all15_original_border_Pfaffians_zero':True,'original_P_nonzero':True,'both_constructed_quadrics_zero':True,'all3_original_linear_forms_zero':True,'h_recovered_from_original_coordinates':True,'all12_coordinates_and_P_regular_at_h1_and_equal_fresh_original_n7_sample':True,'original_256_coefficient_twisted_cyclic_tensor_signs':[t['sign']for t in tensors],'g_top_tensor_eigenvalues':[t['g_top_tensor_eigenvalue']for t in tensors],'V':[encode(v)for v in model['V']],'P':encode(model['P'])});models.append(model)
 geometry=verify_geometry(models[0],K,h,r,literal['Jacobian_ideal']);other=build_candidate(root,K,(3+2*r)*h,-r);assert other['x']==models[0]['x']and other['y']==models[0]['y'];assert other['recovered_h']!=models[0]['recovered_h']and any(a!=b for a,b in zip(other['V'],models[0]['V']))
 return {'geometry':geometry,'generic_original_candidate_and_regular_AS_sample_records':records,'positive_degree1_flattening_minor_at_regular_n7_sample':support_minor,'two_distinct_projective_candidate_points_at_same_generic_coefficient':True,'same_coefficient_marked_involution':'(r,h)->(-r,(3+2*r)*h)','generic_Koszul_AS_inference_uses_written_flat_Frobenius_bar_complex_specialization_proof':True,'allclosed_AS_sufficiency_or_candidate_exhaustion_proved':False,'seconds':time.monotonic()-st}
