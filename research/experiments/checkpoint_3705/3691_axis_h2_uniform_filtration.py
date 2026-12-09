from pathlib import Path
src=Path('work/3679_axis_filtration_setup.py').read_text();exec(compile(src,'axis_generic_setup','exec'))
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
oldH,oldF=H,F;hvalue=2
from flint import fmpq
def special_base(c):
 def ev(q):return sum((fmpq(co)*hvalue**m[0]for m,co in q.to_dict().items()),fmpq(0))
 de=ev(c.den);assert de;return B(sp.Rational(str(ev(c.real)/de))+sp.I*sp.Rational(str(ev(c.imag)/de)))
H2=NativeQuadraticFunctionField(B,special_base(oldH.square))
def sh2(c):return NativeQuadraticFraction(H2,special_base(c.a),special_base(c.b))
F2=NativeQuadraticFunctionField(H2,sh2(oldF.square))
def sf2(c):return NativeQuadraticFraction(F2,sh2(c.a),sh2(c.b))
def decodebase(c):
 def ev(q):return sum((fmpq(v)*hvalue**e for e,v in q),fmpq(0))
 de=ev(c['den']);assert de;return B(sp.Rational(str(ev(c['real'])/de))+sp.I*sp.Rational(str(ev(c['imag'])/de)))
def df2(c):
 a,b,c,d=map(decodebase,c);return NativeQuadraticFraction(F2,NativeQuadraticFraction(H2,a,b),NativeQuadraticFraction(H2,c,d))
aux=json.load(open('work/3680_axis_auxiliary_quadratic.json'));bpsi,cpsi=[df2(aux[k])for k in['b','c']];Q2=NativeQuadraticFunctionField(F2,bpsi*bpsi-4*cpsi)
D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json'))
def dq2(c):return NativeQuadraticFraction(Q2,df2(c[0]),df2(c[1]))
points=[[dq2(c)for c in row]for row in D['points']]
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),oldF.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),oldF.zero)for j in range(16)]for i in range(16)];wd=[NativeQuadraticFraction(Q2,sf2(c),F2.zero)for row in W for c in row]
# Reuse modular embedding at h2 only to choose candidate minors. Full iterated norms test units on all four construction branches and both auxiliary roots.
prime=1013;imod=45;km=4;fm=300
sampleold=sample
def sb2(c):return sb(c)
def shh(c):return(sb2(c.a)+km*sb2(c.b))%prime
def sff(c):return(shh(c.a)+fm*shh(c.b))%prime
roots=sp.sqrt_mod(sff(Q2.square),prime,all_roots=True);assert roots;qm=int(roots[0])
def sample2(c):return(sff(c.a)+qm*sff(c.b))%prime
def unit(n):
 nn=n.norm().norm()
 if not nn:raise NonUnitPivotError('h2 global construction norm zero')
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()};result=certify(wd,Q2,sample2,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True)
norms=result.pop('pivot_norms');rep={'status':'PASS_EXACT_H2_ALL_FOUR_CONSTRUCTED_CLOSED_AS_BY_UNIFORM_KOSZUL_FILTRATION','h':2,'x':'-7/2','sample':[prime,imod,km,fm,qm],'filtration':result,'unit_norm_count':len(norms),'seconds':time.monotonic()-begin,'limitations':['Only h2 four constructed branches, not the other two cubic h roots or all candidates above x=-7/2.','Independent audit pending.']};Path('work/3691_axis_h2_uniform_filtration.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep['status'],rep['seconds'],flush=True)
