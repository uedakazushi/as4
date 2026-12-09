from pathlib import Path
import sys,json,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_resonant_other_s_rational_model import construct_rational_model
st=time.monotonic();root=Path('.');lits=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul_literals.json'));model=construct_rational_model(root,lits);B,F,Q=model['B'],model['F'],model['Q']
def decode(v,K):
 if isinstance(K,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(K,fmpq_mpoly(v['real'],K.context),fmpq_mpoly(v['imag'],K.context),fmpq_mpoly(v['den'],K.context))
 return NativeQuadraticFraction(K,decode(v[0],K.base),decode(v[1],K.base))
scale=decode(json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_projective_classification_literals.json'))['scale_from_original_invariant_frame'],F);W=[scale*v for v in model['W']]
points=[];weights=[1,2,3,5]
for row in model['points']:
 lin=sum((v*w for v,w in zip(row,weights)),Q.zero);assert lin
 points.append([v/lin for v in row]);assert sum((v*w for v,w in zip(points[-1],weights)),Q.zero)==Q.one
print('PASS_EXACT_PROJECTIVE_POINT_RENORMALIZATION',time.monotonic()-st,flush=True)
z=S.Symbol('z');K=S.QQ.algebraic_field(S.sqrt(2));T=K.frac_field(z);ring=T.field.ring;rr=K.from_sympy(S.sqrt(2))
def poly(v):return ring.from_dict({e:K.convert(S.QQ(int(c.numerator),int(c.denominator)))for e,c in v.to_dict().items()})
def frac(num,den):return T.field.new(poly(num),poly(den))
def pair(v):
 return [frac(getattr(v.a,p),v.a.den)+rr*frac(getattr(v.b,p),v.b.den)for p in ['real','imag']]
def co(c):
 cs=c.to_list();assert len(cs)<=2
 vals=[S.QQ.zero]*(2-len(cs))+cs
 return [str(vals[1]),str(vals[0])]
def encpoly(p):
 d=p.to_dict();deg=max((e[0]for e in d),default=0)
 return [co(d.get((j,),K.zero))for j in range(deg+1)]
def encode(v):return {'numer':encpoly(v.numer),'denom':encpoly(v.denom)}
def coeff_residue(pp,phi,g):
 ans=fmpq_poly([])
 for j,(a,b)in enumerate(pp):ans+=(fmpq_poly([0]*j+[fmpq(a)])+phi*fmpq_poly([0]*j+[fmpq(b)]))
 return ans%g
graphs=json.load(open('work/4980_other_s_exception_graphs_verified.json'))['graphs'];fails=[];all_fracs=[]
def register(v,label):
 enc=encode(v)
 for graph in graphs:
  g=fmpq_poly(list(map(fmpq,graph['factor'])));phi=fmpq_poly(list(map(fmpq,graph['r_phi_coefficients'])));den=coeff_residue(enc['denom'],phi,g)
  if not den:fails.append([label,graph['index']])
 all_fracs.append(enc);return len(all_fracs)-1
wdata=[[register(v,f'W{i}:{j}')for j,v in enumerate(pair(w))]for i,w in enumerate(W)]
print('PASS_TYPED_PRIMITIVE_W_COORDINATES',len(all_fracs),'fails',len(fails),time.monotonic()-st,flush=True)
pdata=[[[register(v,f'point{i}:{j}:{k}')for k,v in enumerate(pair(q))]for j,w in enumerate(row)for q in [w.a,w.b]]for i,row in enumerate(points)]
print('PASS_TYPED_NORMALIZED_POINT_COORDINATES',len(all_fracs),'fails',fails,time.monotonic()-st,flush=True)
data={'status':'PASS_EXACT_EIGHT_EXCEPTION_REGULAR_SOURCE_AND_POINT_COORDINATES'if not fails else 'INCOMPLETE_REGULARITY','weights':weights,'fractions':all_fracs,'W':wdata,'points_flat_a_b':pdata,'failed_denominators':fails,'seconds':time.monotonic()-st}
Path('work/4981_other_s_exception_regular_coordinates_verified.json').write_text(json.dumps(data,indent=2)+'\n')
