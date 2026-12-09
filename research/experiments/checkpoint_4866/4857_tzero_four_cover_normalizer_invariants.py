from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();data=json.load(open('work/4856_tzero_four_cover_quadratic_tower.json'));hy=fmpq_mpoly_ctx.get(('h','y'));h,y=hy.gens();uv=fmpq_mpoly_ctx.get(('u','v'));u,v=uv.gens();N0=fmpq_mpoly(data['N0'],hy);N1=fmpq_mpoly(data['N1'],hy);Den=fmpq_mpoly(data['Den'],hy);P12=N0//(-2*h*h);P10=N1//(4*h*h);co,fs=Den.factor();assert co==2 and len(fs)==1 and int(fs[0][1])==2;E9=fs[0][0]
def descend(poly,h_shift=0,u_clear=2):
 d={}
 for (a,b),co in poly.to_dict().items():
  e=int(a)-h_shift-2*int(b);assert e%3==0;e=e//3+u_clear;assert e>=0;d[(e,int(b))]=co
 return uv.from_dict(d)
P6=descend(P12);P5=descend(P10,1);E5=descend(E9);R=u*u-4*u*v+3*v*v-6*u+2*v;F=8*u*u-8*u*v+v*v+40*u-6*v+1
assert P6*P6-4*P5*P5*R==E5*E5*F
assert (2-4*u)**2-12*(u*u-6*u)==4*(u*u+14*u+1);assert R.gcd(F).is_constant();assert R.gcd(E5).is_constant()and F.gcd(E5).is_constant()
G=fmpq_poly([1,0,0,14,0,0,1]);assert G.degree()==6 and G.gcd(G.derivative()).degree()==0
assert (3*h*h*y+1-2*h**3)**2-(h**6+14*h**3+1)==3*h*h*fmpq_mpoly(data['first_quadratic_radicand_R4'],hy)
assert F==(v-4*u-3)**2-8*(u-1)**2
report={'status':'PASS_EXACT_DESCENT_QUADRATIC_TOWER_TO_NORMALIZER_MU3_INVARIANTS_NOT_CLOSED_AS_PROOF','invariants':{'u':'h^3','v':'h^2*y','s_xy':'v*(1+v-u)/u','q_x3':'(1+v-u)^3/u'},'first_radicand_R':str(R),'second_norm_factor_F':str(F),'P6':str(P6),'P5':str(P5),'E5':str(E5),'polynomial_identity':'P6^2-4*P5^2*R=E5^2*F','monic_rank4_model':'eta^2=R; W^2=-P6+2*P5*eta','generic_quartic_polynomial':'W^4+2*P6*W^2+E5^2*F','trace_discriminant':'256*R^2*E5^2*F','R_and_F_coprime':True,'R_and_F_coprime_to_E5':True,'ramification_curve_before_mu3_quotient':'Y^2=h^6+14*h^3+1; squarefree degree6, smooth completion genus2','ramification_curve_quotient':'Y^2=u^2+14*u+1, a rational conic','F_geometric_factorization':'(v-4*u-3-2*sqrt(2)*(u-1))*(v-4*u-3+2*sqrt(2)*(u-1))','generic_D4_monodromy_mathematical_argument':'R is geometrically irreducible: quadratic in v with discriminant4*(u^2+14u+1), nonsquare. F has two distinct geometric linear factors, coprime to R, so R,F squareclasses independent. Norm(-P6+2P5*eta)=E5^2*F nonsquare => degree4 field. Conjugate squareclasses independent over KsqrtR since F remains nonsquare; Galoisclosuredegree8 with involution exchanging two square roots gives D4. Requires full written proof before registration.','closed_AS_sufficiency_or_candidate_exhaustion_proved':False,'seconds':time.monotonic()-st};Path('work/4857_tzero_normalizer_invariant_four_cover.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True);print('P6',P6);print('P5',P5);print('E5',E5)
