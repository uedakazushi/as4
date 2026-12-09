"""Exact generic class-cover quotient, including actual reflection sign."""
from pathlib import Path
import sys,json,time,functools,itertools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_full_candidates import verify_full_models

def verify_resolvent_geometry(root):
 st=time.monotonic();hs=S.Symbol('h');base=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(base,2);h=K(base(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;L=1+alpha;c=25-35*r/2;b=delta**3;u=h**3;y=L*h+delta/h**2;H=delta/h**2;assert c*L==10*delta and c*c==25*b/2 and c*c-4*b==17*b/2
 R4=H**4-4*H**3*y+3*H*H*y*y-6*H+2*y;Q=h**6+c*h**3+b;assert R4==2*L*h**(-5)*Q
 data=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());ctx=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
 def split(text):
  out={(2,0):K.zero,(1,0):K.zero,(0,2):K.zero,(0,0):K.zero}
  for(es,ef,eh,ey,et),co in fmpq_mpoly(text,ctx).to_dict().items():
   if et:continue
   out[(int(es),int(ef))]+=K(int(co.numerator))/int(co.denominator)*H**int(eh)*y**int(ey)
  return[out[e]for e in [(2,0),(1,0),(0,2),(0,0)]]
 (a1,b1,c1,d1),(a2,b2,c2,d2)=[split(text)for text in data['quadrics']];assert not d2;A=a1*c2-a2*c1;B=b1*c2-b2*c1;C=d1*c2;discriminant=B*B-4*A*C;T=H*H*(H+y)**2*(2*H**3-H*H*y+1)**2;assert T and discriminant==T*T*R4 and full_norm(discriminant)
 elliptic_discriminant=16*b*b*(c*c-4*b);assert elliptic_discriminant==136*delta**9;j=256*(c*c-3*b)**3/(b*b*(c*c-4*b));assert j==K(438976)/17;scale=c/5;assert c/scale==5 and b/(scale*scale)==2
 def encode_base(q):return{'real':str(q.real),'imag':str(q.imag),'den':str(q.den)}
 def encode(q):return[encode_base(q.a),encode_base(q.b)]
 report={'status':'PASS_EXACT_THIRD_QUADRATIC_RESOLVENT_GENUS3_CURVE_AND_ORDER3_ELLIPTIC_QUOTIENT','constant_field':'r^2=2,alpha=3+2r,delta=3-2r','coefficient_c':'25-(35/2)*r','coefficient_b':'delta^3=99-70r','fresh_original_q1_q2_third_discriminant_factorization_verified':True,'third_discriminant_equals':'T^2*2*(1+alpha)*h^(-5)*(h^6+c*h^3+delta^3)','T':encode(T),'hyperelliptic_model_over_algebraically_closed_constants':'Z^2=h*(h^6+c*h^3+delta^3)','squarefree_degree7_argument':'delta is a unit and c^2-4*delta^3=(17/2)*delta^3 != 0, so h and the two distinct nonzero cubic-root triples are seven distinct roots.','smooth_projective_genus':3,'order3_automorphism':'(h,Z)->(zeta*h,zeta^2*Z), zeta^3=1','quotient_map':'u=h^3,Y=h*Z','elliptic_quotient':'Y^2=u*(u^2+c*u+delta^3)','elliptic_discriminant':'136*delta^9','elliptic_j_invariant':'438976/17','standard_constant_curve_up_to_constant_twist':'Y^2=X^3+5*X^2+2*X','actual_global_projection_reflection_J_action_or_full_AS_moduli_quotient_proved':False,'all_closed_curve_AS_classification_proved':False,'seconds':time.monotonic()-st};return report

def verify_moduli_quotient(root):
 st=time.monotonic();root=Path(root);models=verify_full_models(root);hs=S.Symbol('h');base=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(base,2);h=K(base(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;L=1+alpha;x=alpha*h*h+(1+delta)/h;y=L*h+delta/h**2;hp=delta/h
 assert alpha*hp**2+(1+delta)/hp==y and L*hp+delta/hp**2==x
 family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());reflection=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
 def decode(v,F):
  if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
  return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
 def encode(v):
  if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return [encode(v.a),encode(v.b)]
 def coefficients(H,Y):
  result=[]
  for text in family['quadrics']:
   out={(2,0):K.zero,(1,0):K.zero,(0,2):K.zero,(0,0):K.zero}
   for(es,ef,eh,ey,et),co in fmpq_mpoly(text,qc).to_dict().items():
    if not et:out[(int(es),int(ef))]+=K(int(co.numerator))/int(co.denominator)*H**int(eh)*Y**int(ey)
   result.append([out[e]for e in [(2,0),(1,0),(0,2),(0,0)]])
  (a,b,c,d),(e,f,g,j)=result;assert not j
  return a*g-e*c,b*g-f*c,d*g
 records=[]
 for rec in models['models']:
  Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));F=IteratedQuadraticAlgebra(Et,decode(rec['f_square_in_full_rank2_s_algebra'],Et));V=[decode(q,F)for q in rec['V']];Z=F.zero
  @functools.cache
  def parameter(text):return sum((F(int(co.numerator))/int(co.denominator)*F(x)**int(a)*F(y)**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),Z)
  raw=[sum((parameter(q)*v for q,v in zip(row,V)if q!='0'),Z)for row in reflection['reflection_T']];assert full_norm(raw[11]);new=[v/raw[11]for v in raw];H=[h,alpha*h,delta/h**2][rec['root_index']];Hnew=1/H;assert -(new[3]-F(x)*new[4]-2*new[6])/(2*new[4])==F(Hnew)
  A,B,C=coefficients(Hnew,x);Snew=new[4];assert not Snew.b
  zz=2*Et(A)*Snew.a+Et(B);assert zz*zz==Et(B*B-4*A*C)
  out={'root_index':rec['root_index'],'raw_v11_unit':True,'marked_root_inverted':True,'new_s_is_in_mu2_invariants':True,'new_discriminant_coordinate':encode(zz),'new_s':encode(Snew.a)}
  if rec['root_index']==2:
   assert not zz.a and zz.b
   T=lambda H,Y:H**2*(H+Y)**2*(2*H**3-H**2*Y+1)**2
   ratio=hp**3/T(Hnew,x)/(h**3/T(H,y))*zz.b;plus=delta**2/h**4
   assert ratio==plus or ratio==-plus
   sign=1 if ratio==plus else -1
   out['hyperelliptic_Z_reflection_sign']=sign;out['Znew_over_Zold']=encode(ratio);out['elliptic_reflection']=f'(u,Y)->(delta^3/u,{sign}*delta^3*Y/u^2)'
   print('PASS_ACTUAL_THIRD_REFLECTION_SIGN',sign,flush=True)
  records.append(out)
  print('PASS_FRESH_FULL_MODEL_REFLECTION',rec['root_index'],time.monotonic()-st,flush=True)
 pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[i][0]]+fw[pairs[i][1]])%6 for i in family['compact_free_rows']]
 for row,(i,j) in zip(family['global_kernel_numerator'],pairs):
  for col,text in enumerate(row):
   for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items():assert (fw[i]+fw[j]-vc[col]-2*a-4*b-3*t)%6==0
 assert(vc[4]-vc[11])%6==0 and(vc[5]-vc[11])%6==1
 # Weight is expressed as the exponent of zeta, for h -> zeta^2*h.
 def base_weight(v):
  if not v:return None
  den={int(e[0])%3 for e in v.den.monoms()};num={int(e[0])%3 for q in [v.real,v.imag]for e in q.monoms()};assert len(den)==len(num)==1,('NOT_HOMOGENEOUS',str(v))
  return 2*(next(iter(num))-next(iter(den)))%3
 splits=[]
 for rec in models['models']:
  Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));F=IteratedQuadraticAlgebra(Et,decode(rec['f_square_in_full_rank2_s_algebra'],Et));V=[decode(q,F)for q in rec['V']]
  for q in [Et.square.a,Et.square.b]:assert base_weight(q)in [None,0]
  for j,v in enumerate(V):
   for fp,q in enumerate([v.a,v.b]):
    for zp,p in enumerate([q.a,q.b]):
     for rp,leaf in enumerate([p.a,p.b]):
      w=base_weight(leaf)
      if w is not None:assert(w+2*fp-2*(vc[j]-vc[11]))%3==0,('BAD_ACTUAL_CYCLIC_V_WEIGHT',rec['root_index'],j,fp,zp,rp)
  if rec['root_index']<2:
   j=rec['root_index'];H=[h,alpha*h][j];rj=[r,-r][j];s0=lambda H,R:4*H**3/((64+44*R)*H**6+4*H**3+20*R-28);s=s0(H,rj);A,B,C=coefficients(H,y);z0=2*A*s+B;assert z0 and z0*z0==Et.square and not(A*s*s+B*s+C)
   w=F.square;assert not(w.a+w.b*z0) and full_norm(w.a-w.b*z0)
   new_s=decode(records[j]['new_s'],Et);target=s0(1/H,-rj);assert new_s.a+new_s.b*z0==target
   splits.append({'root_index':j,'quadratic_etale_algebra_split_over_k_h':True,'discriminant_square_root':encode(z0),'f_zero_s':encode(s),'other_s':encode(-B/A-s),'reflection_sends_f_zero_point_to_other_marked_branch':True,'other_s_f_square_unit':True})
 geometry=verify_resolvent_geometry(root)
 u0,a0,b0=S.symbols('u0 a0 b0');q=u0*(u0*u0+a0*u0+b0);XX=u0+a0+b0/u0;YY=1-b0/u0**2
 assert S.cancel(q*YY**2-XX*(XX*XX-2*a0*XX+a0*a0-4*b0))==0
 assert S.cancel(b0/u0+a0+b0/(b0/u0)-XX)==0
 assert S.cancel(-b0/u0**2*(1-b0/(b0/u0)**2)-YY)==0
 assert 256*S.Rational((100-3*17)**3,17**2*(100-4*17))==S.Rational(941192,289)
 assert records[2]['hyperelliptic_Z_reflection_sign']==-1
 report={'status':'PASS_RESONANT_GENERIC_CLASS_COVER_TWO_RATIONAL_AND_ONE_ELLIPTIC_QUOTIENT_COMPONENTS','actual_original_reflection':records,'first_two_split_invariant_covers':splits,'all_original_global_kernel_mu6_weights_and_all_normalized_V_mu3_weights_verified':True,'third_cover_geometry':geometry,'two_rational_quotient_components':'k(u),u=h^3; reflection swaps the two marked branches of each type','elliptic_quotient':{'source':'Y^2=u*(u^2+c*u+b)','actual_J':'(u,Y)->(b/u,-b*Y/u^2)','map_X':'u+c+b/u','map_Y':'Y*(1-b/u^2)','target':'Y^2=X*(X^2-2*c*X+c^2-4*b)','standard_curve':'Y^2=X^3-10*X^2+17*X','j_invariant':'941192/289'},'total_quotient_components':3,'rational_components':2,'elliptic_components':1,'degree_over_projection_quotient_of_each_component':2,'full_cross_coefficient_generic_orbits_use_complete_normalizer_parent':True,'all_closed_curve_classification_proved':False,'uniform_open_set_of_closed_AS_coefficients_proved':False,'seconds':time.monotonic()-st}
 return report
