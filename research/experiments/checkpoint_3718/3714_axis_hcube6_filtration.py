from pathlib import Path
src=Path('work/3679_axis_filtration_setup.py').read_text();exec(compile(src,'axis_generic_setup','exec'))
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
oldH,oldF=H,F;alpha_expr=sp.real_root(6,3);K=sp.QQ.algebraic_field(sp.I,alpha_expr);alpha=K.from_sympy(alpha_expr);ki=K.from_sympy(sp.I);assert sp.expand(K.ext.as_expr()-alpha_expr-sp.I)==0
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):
  if isinstance(v,type(K.one)):return v
  try:return K.convert(v)
  except Exception:return K.from_sympy(sp.sympify(v))
BA=Adapter()
def special_base(c):
 def ev(q):return sum((K.convert(sp.Rational(str(co)))*alpha**int(m[0])for m,co in q.to_dict().items()),K.zero)
 de=ev(c.den);assert de;return(ev(c.real)+ki*ev(c.imag))/de
assert not special_base(oldH.square)
def sh2(c):return special_base(c.a) # Closed ramified k=0 point.
F2=NativeQuadraticFunctionField(BA,sh2(oldF.square))
def sf2(c):return NativeQuadraticFraction(F2,sh2(c.a),sh2(c.b))
def db(c):
 def ev(q):return sum((K.convert(sp.Rational(str(v)))*alpha**e for e,v in q),K.zero)
 de=ev(c['den']);assert de;return(ev(c['real'])+ki*ev(c['imag']))/de
def df(c):return NativeQuadraticFraction(F2,db(c[0]),db(c[2]))
aux=json.load(open('work/3680_axis_auxiliary_quadratic.json'));bpsi,cpsi=[df(aux[k])for k in['b','c']];Q2=NativeQuadraticFunctionField(F2,bpsi*bpsi-4*cpsi)
D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json'))
def dq(c):return NativeQuadraticFraction(Q2,df(c[0]),df(c[1]))
points=[[dq(c)for c in row]for row in D['points']]
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),oldF.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),oldF.zero)for j in range(16)]for i in range(16)];wd=[NativeQuadraticFraction(Q2,sf2(c),F2.zero)for row in W for c in row]
for trial in sp.primerange(1009,10000):
 if trial%4!=1:continue
 prime=int(trial);iroots=sp.sqrt_mod(-1,prime,all_roots=True);aroots=sp.nthroot_mod(6,3,prime,all_roots=True)
 if not iroots or not aroots:continue
 imod=int(iroots[0]);amod=int(aroots[0]);theta_mod=(imod+amod)%prime
 def sb2(co):
  out=0
  for cq in co.to_list():out=(out*theta_mod+int(cq.numerator)*pow(int(cq.denominator)%prime,-1,prime))%prime
  return out
 try:froots=sp.sqrt_mod(sb2(F2.square),prime,all_roots=True)
 except ValueError:continue
 if not froots:continue
 fm=int(froots[0])
 def sfm(co):return(sb2(co.a)+fm*sb2(co.b))%prime
 try:qroots=sp.sqrt_mod(sfm(Q2.square),prime,all_roots=True)
 except ValueError:continue
 if qroots:break
assert qroots;qm=int(qroots[0])
def sample2(co):return(sfm(co.a)+qm*sfm(co.b))%prime
def absolute_norm(c):
 while isinstance(c,NativeQuadraticFraction):c=c.norm()
 return c
def unit(n):
 if not absolute_norm(n):raise NonUnitPivotError('cube6 norm zero')
assert absolute_norm(F2.square)
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()};result=certify(wd,Q2,sample2,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms')
rep={'status':'PASS_EXACT_H_CUBE6_RAMIFIED_BRANCH_CONSTRUCTED_AS','h_relation':'h³=6,k=0','x_relation':'6x³+125=0','closed_geometric_candidates_per_h':2,'filtration':result,'unit_norm_count':len(norms),'seconds':time.monotonic()-begin,'limitations':['Only ramified h branch; other h branches must be covered separately by prior h-open gcd argument. No ambient exhaustion.']};Path('work/3714_axis_hcube6_filtration.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep['status'],rep['seconds'],flush=True)
