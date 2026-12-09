from pathlib import Path
import sys,json,gzip,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import decode,encode
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import complete_norm,qqpoly,leafpoly
st=time.monotonic();src=construct_third_model(Path('.').resolve());B,K,E,F=[src[k]for k in ['B','K','E','F']];old=src['W'];q=old[1];d=json.load(open('work/5074_third_B14_projectively_regular_tensor.json'));beta=decode(d['eta_scale'],E);Fn=IteratedQuadraticAlgebra(E,decode(d['new_eta_square'],E))
def phi(v):return NativeQuadraticFraction(Fn,v.a,v.b/beta)
W=[decode(v,Fn)for v in d['W']];assert W==[phi(v/q)for v in old];R=[[phi(v/q)for v in row]for row in src['R']];proper=dict(src,F=Fn,W=W,R=R);C,P=compact_recovery(proper);g=qqpoly('2048*u^14-5760*u^13+988497*u^12-34686040*u^11+271466442*u^10-278853880*u^9-986217617*u^8-4932520240*u^7+58247436*u^6-58704560*u^5+10695135*u^4-425080*u^3+2186*u^2+40*u+1');pn,pd=complete_norm(P)
def regular(v):
 if isinstance(v,GaussianMultivariateFraction):return leafpoly(v.den).gcd(g).degree()==0
 return regular(v.a)and regular(v.b)
assert all(regular(v)for row in R+C for v in row);assert pn.gcd(g).degree()==0 and pd.gcd(g).degree()==0
print('PASS_B14_PRIMITIVE_COMPACT_MODEL_AND_PRINCIPAL_PFAFFIAN_UNIT_ALL_BRANCHES',time.monotonic()-st,flush=True)
report={'status':'WIP_B14_POINTS_PENDING','R':[[encode(v)for v in row]for row in R],'W':d['W'],'s_square':d['s_square'],'eta_square':d['new_eta_square'],'principal_P_full16_norm_numerator':str(pn),'principal_P_full16_norm_denominator':str(pd),'norm_comparison_correction':'Earlier W top valuation used full32 while Pf used full16. At same full16 degree normalizing W cancels B14 Pf poles exactly; no Pf vanishing follows. Exact primitive Pf unit proved here.'};Path('work/5075_third_B14_regular_model.json').write_text(json.dumps(report,indent=2)+'\n')
lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));Q=IteratedQuadraticAlgebra(Fn,phi(decode(lit['aux_square'],F)))
points=[[NativeQuadraticFraction(Q,phi(decode(v[0],F)),phi(decode(v[1],F)))for v in row]for row in lit['four_cycle_points']];normalized=[]
for j,row in enumerate(points):
 scale=sum((c*v for c,v in zip([1,2,3,5],row)),Q.zero);vv=[v/scale for v in row];assert all(v*scale==w for v,w in zip(vv,row));normalized.append(vv);print('B14_POINT_NORMALIZED',j,time.monotonic()-st,flush=True)
for coordinate in [1,2,3,0]:
 gamma=normalized[0][coordinate].b
 if not gamma:continue
 square=gamma*gamma*Q.square;n,dd=complete_norm(square);print('B14_AUX_SCALE',coordinate,'regular',regular(square),'normgcd',n.gcd(g).degree(),dd.gcd(g).degree(),time.monotonic()-st,flush=True)
 if not regular(square)or n.gcd(g).degree()>0 or dd.gcd(g).degree()>0:continue
 pp=[]
 for j,row in enumerate(normalized):
  rr=[]
  for k,v in enumerate(row):
   c=v.b/gamma;assert c*gamma==v.b
   if not regular(v.a)or not regular(c):break
   rr.append([encode(v.a),encode(c)])
  if len(rr)!=4:break
  pp.append(rr)
 if len(pp)!=4:continue
 report.update(status='PASS_B14_REGULAR_PRIMITIVE_MODEL_POINTS_AND_TWO_NEW_QUADRATIC_GENERATORS',aux_square=encode(square),four_cycle_points=pp,auxiliary_scale=encode(gamma),auxiliary_scale_coordinate=coordinate,seconds=time.monotonic()-st);Path('work/5075_third_B14_regular_model.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True);break
else:print('WIP_B14_NO_FULL_UNIT_POINT_AUX_GENERATOR',time.monotonic()-st,flush=True)
