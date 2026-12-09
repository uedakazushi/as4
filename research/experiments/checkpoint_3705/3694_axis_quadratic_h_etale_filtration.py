from pathlib import Path
src=Path('work/3679_axis_filtration_setup.py').read_text();exec(compile(src,'axis_generic_setup','exec'))
import importlib.util
spec=importlib.util.spec_from_file_location('etale_filtration','work/3693_apolar_etale_filtration.py');etale=importlib.util.module_from_spec(spec);spec.loader.exec_module(etale);certify=etale.certify;NonUnitPivotError=etale.NonUnitPivotError
oldH,oldF=H,F;Base2=NativeQuadraticFunctionField(B,B(2));hvalue=-Base2.one+Base2.generator/2
from flint import fmpq
def special_base(c):
 def ev(q):return sum((Base2(B(sp.Rational(str(co))))*hvalue**m[0]for m,co in q.to_dict().items()),Base2.zero)
 de=ev(c.den);assert de;return(ev(c.real)+Base2(B(sp.I))*ev(c.imag))/de
H2=NativeQuadraticFunctionField(Base2,special_base(oldH.square))
def sh2(c):return NativeQuadraticFraction(H2,special_base(c.a),special_base(c.b))
F2=NativeQuadraticFunctionField(H2,sh2(oldF.square))
def sf2(c):return NativeQuadraticFraction(F2,sh2(c.a),sh2(c.b))
def decodebase(c):
 def ev(q):return sum((Base2(B(sp.Rational(str(v))))*hvalue**e for e,v in q),Base2.zero)
 de=ev(c['den']);assert de;return(ev(c['real'])+Base2(B(sp.I))*ev(c['imag']))/de
def df2(c):
 a,b,c,d=map(decodebase,c);return NativeQuadraticFraction(F2,NativeQuadraticFraction(H2,a,b),NativeQuadraticFraction(H2,c,d))
aux=json.load(open('work/3680_axis_auxiliary_quadratic.json'));bpsi,cpsi=[df2(aux[k])for k in['b','c']];Q2=NativeQuadraticFunctionField(F2,bpsi*bpsi-4*cpsi)
D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json'))
def dq2(c):return NativeQuadraticFraction(Q2,df2(c[0]),df2(c[1]))
points=[[dq2(c)for c in row]for row in D['points']]
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),oldF.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),oldF.zero)for j in range(16)]for i in range(16)];wd=[NativeQuadraticFraction(Q2,sf2(c),F2.zero)for row in W for c in row]
# Reuse modular embedding at h2 only to choose candidate minors. Full iterated norms test units on all four construction branches and both auxiliary roots.
def sb2(c):return sb(c)
for trial_prime in sp.primerange(1009,10000):
 if trial_prime%4!=1:continue
 prime=int(trial_prime);iroots=sp.sqrt_mod(-1,prime,all_roots=True);broots=sp.sqrt_mod(2,prime,all_roots=True)
 if not iroots or not broots:continue
 imod=int(iroots[0]);base_mod=int(broots[0]);hmod=(-1+base_mod*pow(2,-1,prime))%prime
 def sg(c):return(sb2(c.a)+base_mod*sb2(c.b))%prime
 try:kroots=sp.sqrt_mod(sg(H2.square),prime,all_roots=True)
 except ValueError:continue
 if not kroots:continue
 km=int(kroots[0])
 def shh(c):return(sg(c.a)+km*sg(c.b))%prime
 try:froots=sp.sqrt_mod(shh(F2.square),prime,all_roots=True)
 except ValueError:continue
 if not froots:continue
 fm=int(froots[0])
 def sff(c):return(shh(c.a)+fm*shh(c.b))%prime
 try:roots=sp.sqrt_mod(sff(Q2.square),prime,all_roots=True)
 except ValueError:continue
 if roots:break
assert roots;qm=int(roots[0])
def sample2(c):return(sff(c.a)+qm*sff(c.b))%prime
def unit(n):
 nn=n.norm().norm().norm()
 if not nn:raise NonUnitPivotError('quadratic h global construction norm zero')
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()};result=certify(wd,Q2,sample2,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True)
norms=result.pop('pivot_norms');rep={'status':'PASS_EXACT_QUADRATIC_H_ALL_EIGHT_CONSTRUCTED_CLOSED_AS_BY_UNIFORM_KOSZUL_FILTRATION','h':'h²+2h+1/2=0','x':'-7/2','sample':[prime,imod,base_mod,hmod,km,fm,qm],'filtration':result,'unit_norm_count':len(norms),'seconds':time.monotonic()-begin,'limitations':['Eight quadratic-h branches only; four h2 branches are certified separately. No ambient candidate exhaustion.','Independent audit pending.']};Path('work/3692_axis_quadratic_h_uniform_filtration.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep['status'],rep['seconds'],flush=True)
