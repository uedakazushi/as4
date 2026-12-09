"""Fresh primitive candidate, closed boundaries, actual normalizer and two-chart open."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_other_s_rational_model import construct_rational_model
from first_I_tzero_resonant_quartic import build_candidate,original_tensors

def verify_projective_classification(root,literals,points):
 st=time.monotonic();fresh=construct_rational_model(root,points);B,F,Wraw,R,u=[fresh[k]for k in ['B','F','W','R','u']];zs=S.Symbol('z');z=F(B(zs));r=F.generator

 def decode(v,K):
  if isinstance(K,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(K,fmpq_mpoly(v['real'],K.context),fmpq_mpoly(v['imag'],K.context),fmpq_mpoly(v['den'],K.context))
  return NativeQuadraticFraction(K,decode(v[0],K.base),decode(v[1],K.base))

 def encode(v):
  if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return[encode(v.a),encode(v.b)]

 def constant(v):
  return all(not any(e)for leaf in [v.a,v.b]for pp in [leaf.real,leaf.imag,leaf.den]for e in pp.monoms())
 U=[decode(v,F)for v in literals['primitive_compact_coordinates']];scale=decode(literals['scale_from_original_invariant_frame'],F);bezout=[decode(v,F)for v in literals['bezout_coefficients']];assert sum((a*b for a,b in zip(bezout,U)),F.zero)==F.one
 assert all(leaf.den.total_degree()==0 and leaf.real.total_degree()<=8 and not leaf.imag for v in U for leaf in [v.a,v.b])
 one=F.one;H=[{1:one,4:one},{3:one,12:one},{7:u,13:u},{11:u,14:u},{15:one},{5:u}]
 for k,(i,j)in enumerate(itertools.combinations(range(4),2)):
  co=one/(2*F(S.I))*(u if k>=3 else one);H.append({4*i+j:co,4*j+i:-co})
 Cmat=[[scale*sum((ca*Wraw[16*a+b]*cb for a,ca in H[i].items()for b,cb in H[j].items()),F.zero)for j in range(12)]for i in range(12)];assert all(Cmat[i][j]==-Cmat[j][i]for i in range(12)for j in range(12));family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());pairs=list(itertools.combinations(range(12),2));assert U==[Cmat[pairs[k][0]][pairs[k][1]]for k in family['compact_free_rows']]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*Cmat[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
 P=pf(tuple(range(6)));assert full_norm(P)
 for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
 cc=(835-592*r)/2116;kappa=(40*r-57)/7;b=(3819-2700*r)/2116;a=(1273-900*r)/2116;delta=3-2*r
 assert U[4]==(z*z-a)*(z*z-cc)**2*(z*z-cc*kappa)
 lambda5=U[5]/(z*(z*z-cc)**2*(z*z-cc*kappa));assert constant(lambda5)and full_norm(lambda5)
 Pshape=(z*z-b)**2*(z*z-cc)**3*(z*z-cc*kappa)**3*(z*z+a)**4;lambdaP=P/Pshape;assert constant(lambdaP)and full_norm(lambdaP)
 assert (b-cc*kappa)/(b-cc)==delta and(a-cc*kappa)/(a-cc)==delta**2 and(-a-cc*kappa)/(-a-cc)==-delta
 assert full_norm(kappa*(kappa-delta)*(kappa-delta**2)*(kappa-1))
 W=[scale*v for v in Wraw]
 print('PASS_FRESH_PRIMITIVE_P1_CANDIDATE_BEZOUT_PFAFFIANS_AND_ALL_CLOSED_DIVISORS',time.monotonic()-st,flush=True)
 primitive_U=U
 def evaluate_leaf(v,at):
  den=v.den(at);assert den;return B(S.Rational(str(v.real(at))))/B(S.Rational(str(den)))+B(S.I)*B(S.Rational(str(v.imag(at))))/B(S.Rational(str(den)))
 def evaluate(v,at):return F(evaluate_leaf(v.a,at))+r*F(evaluate_leaf(v.b,at))
 def infinity_leaf(v):
  den_degree=v.den.total_degree();lc=v.den.leading_coefficient();out=B.zero
  for pol,im in [(v.real,False),(v.imag,True)]:
   if not pol:continue
   degree=pol.total_degree();assert degree<=den_degree
   if degree==den_degree:out+=B(S.Rational(str(pol.leading_coefficient()))/S.Rational(str(lc)))*(B(S.I)if im else B.one)
  return out
 def infinity(v):return F(infinity_leaf(v.a))+r*F(infinity_leaf(v.b))
 W0=[evaluate(v,0)for v in W];Wi=[infinity(v/z**8)for v in W];assert any(full_norm(v)for v in W0)and any(full_norm(v)for v in Wi)
 hs=S.Symbol('h');BH=GaussianMultivariateFunctionField(hs);KH=IteratedQuadraticAlgebra(BH,2);h=KH(BH(hs));rh=KH.generator;model=build_candidate(root,KH,h,rh);S0=(64+44*rh)*h**6+4*h**3+20*rh-28;original=original_tensors(model,KH);gw=[0,2,2,1];kappa=(40*r-57)/7

 def constant_image(q,U,Rsign):
  def base(v):
   def poly(pp):
    assert all(int(e[0])%3==0 for e in pp.monoms());return sum((F(int(c.numerator))/int(c.denominator)*U**(int(e[0])//3)for e,c in pp.to_dict().items()),F.zero)
   return(poly(v.real)+F(S.I)*poly(v.imag))/poly(v.den)
  return base(q.a)+Rsign*base(q.b)
 def conj_i(v):
  if isinstance(v,GaussianMultivariateFraction):return GaussianMultivariateFraction(v.K,v.real,-v.imag,v.den,False)
  return NativeQuadraticFraction(v.F,conj_i(v.a),conj_i(v.b))
 reports=[]
 for name,U,Rsign,boundary in [('z0',kappa,r,W0),('zinfinity',F.one,-r,Wi)]:
  for sign,rec in enumerate(original):
   target=[constant_image(S0*v/h**sum(gw[j]for j in[i//64,(i//16)%4,(i//4)%4,i%4]),U,Rsign)for i,v in enumerate(rec['tensor'])];actual=boundary if sign==0 else[conj_i(v)for v in boundary];index=next(i for i,v in enumerate(target)if full_norm(v));ratio=actual[index]/target[index];assert full_norm(ratio)and all(a==ratio*b for a,b in zip(actual,target)),('BOUNDARY_NOT_EQUAL',name,sign)
   print('PASS_EXACT_BOUNDARY_ORIGINAL_256_TENSOR_TRANSFER',name,sign,time.monotonic()-st,flush=True)
  reports.append({'boundary':name,'fzero_parameter_u':'kappa'if name=='z0'else'1','fzero_r_choice':'r'if name=='z0'else'-r','both_original256_tensor_lines_equal':True,'AS_transfer_from_716':True,'full_Aut_transfer_from_717':'Gm x mu2'})
 boundary_reports=reports
 U=primitive_U
 Cm=(835+592*r)/2116;km=(-40*r-57)/7;m=(1273+900*r)/23;assert full_norm(m)and m*m==Cm*km/cc
 @functools.cache
 def pol(text,sign):return sum((F(int(c.numerator))/int(c.denominator)*(sign*m*z)**int(e[0])for e,c in fmpq_mpoly(text,B.context).to_dict().items()),F.zero)
 def base(v,sign):return(pol(str(v.real),sign)+F(S.I)*pol(str(v.imag),sign))/pol(str(v.den),sign)
 def target(v,sign):return base(v.a,sign)-r*base(v.b,sign)
 perm=[3,2,1,0];reflected=[u**sum(j in [1,2]for j in[a,b,c,d])*W[64*perm[a]+16*perm[b]+4*perm[c]+perm[d]]for a,b,c,d in itertools.product(range(4),repeat=4)];matches=[]
 for sign in [1,-1]:
  image=[target(v,sign)for v in W];idx=next(i for i,v in enumerate(image)if full_norm(v));ratio=reflected[idx]/image[idx]
  if full_norm(ratio)and all(a==ratio*b for a,b in zip(reflected,image)):matches.append(sign);print('PASS_ACTUAL_REFLECTION_SIGN',sign,time.monotonic()-st,flush=True)
 assert len(matches)==1
 assert matches==[1]
 @functools.cache
 def negpol(text):return sum((F(int(c.numerator))/int(c.denominator)*(-z)**int(e[0])for e,c in fmpq_mpoly(text,B.context).to_dict().items()),F.zero)
 def negbase(v):return(negpol(str(v.real))+F(S.I)*negpol(str(v.imag)))/negpol(str(v.den))
 def neg(v):return negbase(v.a)+r*negbase(v.b)
 epsilon=[1,-1,1,-1,-1,1,-1,1,-1,1,1,-1]
 assert all(neg(v)==-e*v for v,e in zip(U,epsilon))
 for j,v in enumerate(W):
  word=[j//64,(j//16)%4,(j//4)%4,j%4];factor=(-1)**sum(k in [1,3]for k in word);assert factor*v==-neg(v)
 print('PASS_ALL_ACTUAL_OTHER_S_REFLECTION_AND_G_TENSOR_ACTIONS',time.monotonic()-st,flush=True)
 # Exact rational norm intersection of the two certified AS opens.
 D=fmpq_poly(list(map(fmpq,points['localization_D_coefficients'])));ma,mb=fmpq(1),fmpq(0);aa=[];bb=[];am,bm=fmpq(1273,23),fmpq(900,23)
 for co in D.coeffs():aa.append(co*ma);bb.append(co*mb);ma,mb=ma*am+2*mb*bm,ma*bm+mb*am
 Ap,Bp=fmpq_poly(aa),fmpq_poly(bb);N=Ap*Ap-2*Bp*Bp;E=D.gcd(N);E=E/E.leading_coefficient();assert N.degree()==442 and E.degree()==77 and E.gcd(E.derivative()).degree()==0 and list(map(str,E.coeffs()))==literals['two_chart_E77_coefficients'];assert not D%E and not N%E;Fp,Gp=D//E,N//E
 witness=literals['two_chart_positive_resultant_witness'];p=witness['prime'];assert S.isprime(p)
 def qm(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 fp=nmod_poly([qm(c)for c in Fp.coeffs()],p);gp=nmod_poly([qm(c)for c in Gp.coeffs()],p);assert [fp.degree(),gp.degree()]==witness['degrees']==[144,365];resultant=int(fp.resultant(gp));assert resultant==witness['nonzero_modular_resultant_of_exact_cofactors']==344
 return {'status':'PASS_OTHER_S_PRIMITIVE_BOUNDARY_AS_TWO_CHART_E77_AND_COMPLETE_ORBIT_DATA','fresh_original_model_seconds':fresh['model_seconds'],'primitive_compact_P1_map_degree':8,'basepoint_free_Bezout_identity_verified':True,'all15_original_border_Pfaffians_zero':True,'primitive_P_unit_constant':encode(lambdaP),'primitive_P_shape':'(z²-b)^2*(z²-C)^3*(z²-C*kappa)^3*(z²+a)^4','V4_shape':'(z²-a)*(z²-C)^2*(z²-C*kappa)','V5_unit_constant':encode(lambda5),'V5_shape':'z*(z²-C)^2*(z²-C*kappa)','AS_forbidden_extra_V4_zero':'z²=a ->u=delta² ->xy17','Pzero_extra_branch':'z²=-a ->u=-delta ->xy1','closed_boundary_AS_and_full_Aut_transfers':boundary_reports,'actual_reflection_z_action':'(r,u,z)->(-r,1/u,((1273+900r)/23)*z)','actual_reflection_matrix':'J diag(1,u,u,1)','actual_g_action':'z->-z; g^4W(z)=-W(-z)','whole256_actual_J_and_g_actions_verified':True,'all12_primitive_g_parities_verified':True,'two_chart_AS_open_QQ_E_degree':77,'E_coefficients':list(map(str,E.coeffs())),'exact_two_chart_D_norm_gcd_verified':True,'cofactor_degrees':[144,365],'positive_modular_cofactor_resultant':{'prime':p,'value':resultant},'all_closed_AS_orbit_and_Aut_inference_requires_written_intrinsic_normalizer_argument':True,'all_closed_other_s_AS_sufficiency_not_proved_at_E_roots_except_two_boundaries':True,'seconds':time.monotonic()-st}
