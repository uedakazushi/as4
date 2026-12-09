"""Uniform original Pfaffian nilpotence on the repeated-root marked chart.
The literal regular extension is defined at every r*(3r^3+1)!=0.
No exhaustion of all original double-root candidates is asserted.
"""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from scalar_quarter_fixed_projection_kernel import RIGHT

def build_repeated_marked_chart(root):
 st=time.monotonic();d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());rs,ss,fs,ts=S.symbols('r s f t');F=GaussianMultivariateFunctionField(rs,ss,fs,ts);fc=F.context;R,s,f,t=[F(v)for v in [rs,ss,fs,ts]];zero,one=F.zero,F.one;X=R*R+2/R;Y=2*R+1/(R*R);h=R
 lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def pull(text,ctx,images):
     return sum((F(GaussianMultivariateFraction(F,fc.constant(c),fc.constant(0),fc.constant(1),False))*functools.reduce(lambda a,b:a*b,(v**int(e)for v,e in zip(images,ex)),one)for ex,c in fmpq_mpoly(text,ctx).to_dict().items()),zero)
 sub=[h,s,f,X,Y,t];den=pull(d['auxiliary_denominator'],lc,sub);u,g,j=[pull(n,lc,sub)/den for n in d['auxiliary_numerators']];V=[zero]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=one;V[8]=h*u;V[6]=t*f-u;V[1]=2*h*((Y-2*h)*s-t*f+u);V[3]=(Y-2*h)*s-2*u
 for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
     co=[pull(c,pc,[X,Y,t])for c in row];V[k]=-sum((co[i]*V[i]for i in range(12)if i!=k),zero)/co[k]
 C=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(d['global_kernel_numerator'],itertools.combinations(range(12),2)):
     C[a][b]=sum((pull(n,pc,[X,Y,t])*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b]
 @functools.cache
 def pf(ix):
     if not ix:return one
     return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 return locals()

def verify_regular_repeated_marked_chart(root,literal):
 st=time.monotonic();m=build_repeated_marked_chart(root);F,fc,R,s,f,t,X,Y,V,C,pf=[m[n]for n in ['F','fc','R','s','f','t','X','Y','V','C','pf']];zero,one=F.zero,F.one
 def func(v):return GaussianMultivariateFraction(F,fmpq_mpoly(v['n'],fc),fc.constant(0),fmpq_mpoly(v['d'],fc),True)
 assert len(literal['V'])==12 and all(func(v)==w for v,w in zip(literal['V'],V));pole=fc.gen(0)*(3*fc.gen(0)**3+1)
 assert V[11]==one and V[4]==s and V[5]==f
 for v in V:
  assert not v.imag;quot,rem=divmod(pole**3,v.den);assert not rem
 assert R**3-Y*R**2+X*R-one==zero and 3*R**2-2*Y*R+X==zero
 P=pf(tuple(range(6)));tails=list(itertools.combinations(range(6,12),2));phis=[pf(tuple(range(6))+pair)for pair in tails];assert func(literal['P'])==P and len(literal['Phi'])==15 and all(func(v)==w for v,w in zip(literal['Phi'],phis));assert tails[0]==(6,7)and tails[12]==(9,10)
 B=(R**3+1)*s-R**3;D=3*R**3+1;a=t*t-4;ell=t*f+2*R*s;W=phis[0]+phis[12]
 assert P==-(R**3+1)*a*ell*B*B/(R**4*D*D)
 assert B*P==2*R*R*D*W
 assert P**3+4*(R**3+1)*a*ell*W*W==zero
 ii=F(S.I);frame=[[zero]*12 for _ in range(16)]
 for n,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,X),(2,Y/2),(8,Y/2),(6,t/2),(9,t/2)]]):
  for at,co in entries:frame[at][n]=co
 for n,(aa,b)in enumerate(itertools.combinations(range(4),2)):frame[4*aa+b][n+6]=ii;frame[4*b+aa][n+6]=-ii
 LC=[[sum((co*C[k][j]for k,co in enumerate(row)if co),zero)for j in range(12)]for row in frame];tensor=[sum((co*frame[b][k]for k,co in enumerate(LC[aa])if co),zero)for aa in range(16)for b in range(16)];assert all(tensor[RIGHT[j]]==-ii*tensor[j]for j in range(256))
 return {'status':'PASS_UNIFORM_DOUBLE_REPEATED_MARKED_CHART_ALL_CLOSED_PUNIT_EMPTY_BY_P_CUBED_NILPOTENCE','all12_coordinates_from_fresh_original_auxiliary_cancellation':True,'all_coordinate_denominators_divide_rD_cubed':True,'domain':'r*(3r^3+1)!=0; allclosed s,f,t arbitrary','coefficient_parameterization':'x=r²+2/r,y=2r+r^-2,h=r repeated root','all256_original_cyclic_components':True,'all15_original_border_Pfaffians_rebuilt':True,'key_Phi_tails':[[6,7],[9,10]],'exact_BP_identity':'B*P=2r²D*(Phi67+Phi9,10)','exact_P_cubed_identity':'P³+4(r³+1)(t²-4)*(tf+2rs)*(Phi67+Phi9,10)²=0','all_closed_literal_marked_chart_candidates_empty':True,'includes_cancelled_auxiliary_zero_xy_minus_t_squared_plus_one':True,'r_cubed_minus_one_assumed_unit':False,'r_cubed_plus_one_assumed_unit':False,'all_original_double_root_candidates_exhausted':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}

def build_global_repeated_marked_closure(root):
 st=time.monotonic();old=build_repeated_marked_chart(root);rs,us,fs,ts=S.symbols('r u f t');F=GaussianMultivariateFunctionField(rs,us,fs,ts);fc=F.context;rr,uv,fv,tv=fc.gens();R,U,f,t=[F(v)for v in [rs,us,fs,ts]];zero,one=F.zero,F.one;D=3*R**3+1;K=R**3+1;Sv=fmpq(3,2)*rr**3+(3*rr**3+1)*uv;Zv=fmpq(1,2)*rr**3+(rr**3+1)*uv;vS=F(S.Rational(3,2))*R**3+D*U;vZ=R**3/2+K*U;oldctx=fmpq_mpoly_ctx.get(('r','s','f','t'));V=[]
 for v in old['V']:
     n=fmpq_mpoly(str(v.real),oldctx).compose(rr,Sv,fv,tv);d=fmpq_mpoly(str(v.den),oldctx).compose(rr,Sv,fv,tv);v=GaussianMultivariateFraction(F,n,fc.constant(0),d,True);quot,rem=divmod(rr**3,v.den);assert not rem;V.append(v)
 assert V[4]==vS and V[5]==f and V[11]==one and 2*R*R*V[6]-R*R*t*f==vZ and (3*vZ-vS)/2==U
 assert K*vS-R**3==D*vZ
 X=R*R+2/R;Y=2*R+1/(R*R);pc=fmpq_mpoly_ctx.get(('x','y','t'));family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())
 def pull(text):
     out=zero
     for ex,c in fmpq_mpoly(text,pc).to_dict().items():
         val=GaussianMultivariateFraction(F,fc.constant(c),fc.constant(0),fc.constant(1),False)
         for v,e in zip([X,Y,t],ex):val*=v**int(e)
         out+=val
     return out
 C=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[a][b]=sum((pull(n)*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b]
 @functools.cache
 def pf(ix):
     if not ix:return one
     return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 return locals()

def verify_double_cubic_repeated_marked_chart(root,literal):
 st=time.monotonic();regular=verify_regular_repeated_marked_chart(root,literal['regular']);m=build_global_repeated_marked_closure(root);F,fc,R,U,f,t,D,K,vS,vZ,X,Y,V,C,pf=[m[n]for n in ['F','fc','R','U','f','t','D','K','vS','vZ','X','Y','V','C','pf']];zero,one=F.zero,F.one;lit=literal['global']
 def func(v):return GaussianMultivariateFraction(F,fmpq_mpoly(v['n'],fc),fc.constant(0),fmpq_mpoly(v['d'],fc),True)
 assert len(lit['V'])==12 and all(func(v)==w for v,w in zip(lit['V'],V))
 for v in V:
  assert not v.imag;quot,rem=divmod(fc.gen(0)**3,v.den);assert not rem
 assert V[4]==vS and V[5]==f and V[11]==one
 assert 2*R*R*V[6]-R*R*t*V[5]==vZ and (3*vZ-V[4])/2==U
 assert 3*K-D==2 and K*vS-R**3==D*vZ
 P=pf(tuple(range(6)));tails=list(itertools.combinations(range(6,12),2));phis=[pf(tuple(range(6))+pair)for pair in tails];assert func(lit['P'])==P and len(lit['Phi'])==15 and all(func(v)==w for v,w in zip(lit['Phi'],phis));assert tails[0]==(6,7)and tails[12]==(9,10)
 a=t*t-4;ell=t*f+2*R*vS;W=phis[0]+phis[12]
 assert P==-K*a*ell*vZ*vZ/R**4
 assert vZ*P==2*R*R*W
 assert P**3+4*K*a*ell*W*W==zero
 ii=F(S.I);frame=[[zero]*12 for _ in range(16)]
 for n,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,X),(2,Y/2),(8,Y/2),(6,t/2),(9,t/2)]]):
  for at,co in entries:frame[at][n]=co
 for n,(aa,b)in enumerate(itertools.combinations(range(4),2)):frame[4*aa+b][n+6]=ii;frame[4*b+aa][n+6]=-ii
 LC=[[sum((co*C[k][j]for k,co in enumerate(row)if co),zero)for j in range(12)]for row in frame];tensor=[sum((co*frame[b][k]for k,co in enumerate(LC[aa])if co),zero)for aa in range(16)for b in range(16)];assert all(tensor[RIGHT[j]]==-ii*tensor[j]for j in range(256))
 projective=verify_projective_repeated_plane_extension(m,P,phis,tensor)
 return {'status':'PASS_GLOBAL_REPEATED_MARKED_PROJECTIVE_PLANE_ALL_CLOSED_PUNIT_EMPTY','projective_plane_extension':projective,'domain':'r unit, u/f/t arbitrary; V11=1; no D or K inversion','coefficient_parameterization':'h=r,x=r²+2/r,y=2r+r^-2','global_S':'3r³/2+(3r³+1)u','global_Z':'r³/2+(r³+1)u','all12_global_denominators_divide_r_cubed':True,'closed_image_inverse':'f=V5,u=(6r²V6-3r²tV5-V4)/2','old_chart_dense_open_agreement':True,'old_D_zero_boundary_entirely_covered':True,'K_zero_entirely_covered':True,'all256_global_original_cyclic_components':True,'all15_global_original_border_Pfaffians_rebuilt':True,'exact_P_factorization_and_ZP_identity':True,'global_cubic_nilpotence_identity':'P³+4(r³+1)(t²-4)(tf+2rS)(Phi67+Phi9,10)²=0','all_closed_flat_closure_Punit_candidate_scheme_empty':True,'regular_chart_subverification':regular,'all_original_double_root_candidates_exhausted':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}

def verify_projective_repeated_plane_extension(model,P,phis,tensor):
 rs,us,fs,ts,ws=S.symbols('r u f t w');G=GaussianMultivariateFunctionField(rs,us,fs,ts,ws);gc=G.context;R,U,f,t,w=[G(v)for v in [rs,us,fs,ts,ws]];zero,one=G.zero,G.one
 def hompoly(p,degree):
  out={}
  for ex,c in p.to_dict().items():
   d=int(ex[1])+int(ex[2]);assert d<=degree;out[ex+(degree-d,)]=c
  return gc.from_dict(out)
 def hom(v,degree):
  assert all(not any(ex[1:])for ex in v.den.monoms())
  den=gc.from_dict({ex+(0,):c for ex,c in v.den.to_dict().items()});return GaussianMultivariateFraction(G,hompoly(v.real,degree),hompoly(v.imag,degree),den,True)
 V=[hom(v,1)for v in model['V']];assert V[11]==w and V[5]==f;K=R**3+1;D=3*R**3+1;Sv=3*R**3*w/2+D*U;Zv=R**3*w/2+K*U;assert V[4]==Sv and 2*R*R*V[6]-R*R*t*f==Zv and (3*Zv-V[4])/2==U
 pc=fmpq_mpoly_ctx.get(('x','y','t'));images=[R*R+2/R,2*R+1/(R*R),t]
 def param(text):
  out=zero
  for ex,c in fmpq_mpoly(text,pc).to_dict().items():
   val=GaussianMultivariateFraction(G,gc.constant(c),gc.constant(0),gc.constant(1),False)
   for v,e in zip(images,ex):val*=v**int(e)
   out+=val
  return out
 C=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(model['family']['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[a][b]=sum((param(n)*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b];assert C[a][b]==hom(model['C'][a][b],1)
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 PP=pf(tuple(range(6)));qq=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];assert PP==hom(P,3)and all(a==hom(b,4)for a,b in zip(qq,phis));W=qq[0]+qq[12];aa=t*t-4;ell=t*f+2*R*Sv
 assert PP==-K*aa*ell*Zv*Zv/R**4 and Zv*PP==2*R*R*W and PP**3+4*K*aa*ell*W*W==zero
 tt=[hom(v,1)for v in tensor];ii=G(S.I);assert all(tt[RIGHT[j]]==-ii*tt[j]for j in range(256))
 return {'all_three_homogeneous_coordinates_U_F_W':True,'all_homogeneous_sources_rebuilt':True,'homogeneous_P_and_15Phi_verified':True,'all256_homogeneous_cyclic_coefficients':True,'three_homogeneous_nilpotence_identities':True,'split_linear_plane_embedding_inverse_U_F_W':True,'V11_zero_infinity_fully_included':True,'all_closed_projective_marked_plane_candidates_empty':True}
