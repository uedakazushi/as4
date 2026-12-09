from pathlib import Path
import json
from flint import fmpq,fmpq_poly
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_two_filtration_degree14_open.py').read_text();exec(compile(src[:src.index('# Find an embedding')],'generic_axis_quadratic_setup','exec'))
D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_two_filtration_degree14_open_certificate.json'));labels={}
def remember(p,label):
 assert p
 if p.is_constant():return
 q=p/p.leading_coefficient();labels.setdefault(str(q),set()).add(label)
def rb(c,label):remember(c.den,label)
def rh(c,label):rb(c.a,label);rb(c.b,label)
def rf(c,label):rh(c.a,label);rh(c.b,label)
def rq(c,label):rf(c.a,label);rf(c.b,label)
def dp(a):return B.context.from_dict({(int(e),):fmpq(c)for e,c in a})
def db(c):return GaussianMultivariateFraction(B,dp(c['real']),dp(c['imag']),dp(c['den']),False)
def df(c):
 a,b,c,d=map(db,c);return NativeQuadraticFraction(F,NativeQuadraticFraction(H,a,b),NativeQuadraticFraction(H,c,d))
def dq(c):return NativeQuadraticFraction(Q,df(c[0]),df(c[1]))
points=[[dq(c)for c in row]for row in D['points']];norms=[df(c)for c in D['pivot_norms']]
rb(H.square,'H_square_coeff_den');v=H.square;remember(v.real*v.real+v.imag*v.imag,'H_discriminant_num')
rh(F.square,'F_square_coeff_den');v=F.square.norm();remember(v.den,'F_discriminant_den');remember(v.real*v.real+v.imag*v.imag,'F_discriminant_num')
rf(Q.square,'Q_square_coeff_den');v=Q.square.norm().norm();remember(v.den,'Q_discriminant_den');remember(v.real*v.real+v.imag*v.imag,'Q_discriminant_num')
for v in[2*hh**3+1,4*hh**3+1,8*hh**9+36*hh**6+36*hh**3+9]:remember(v.real,'construction_s_recovery')
rh(f2den,'q2_leading_coeff_den');v=f2den.norm();remember(v.real*v.real+v.imag*v.imag,'q2_leading_coeff_num')
for v in V:rf(v,'original_V_den')
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)]
for row in C+frame+R+W:
 for c in row:rf(c,'original_tensor_coeff_den')
for row in points:
 for c in row:rq(c,'filtration_point_coeff_den')
for n in norms:
 v=n.norm().norm();remember(v.den,'pivot_norm_den');remember(v.real*v.real+v.imag*v.imag,'pivot_norm_num')
v=db(D['principal_Pf_norm']);remember(v.den,'principal_Pf_norm_den');remember(v.real*v.real+v.imag*v.imag,'principal_Pf_norm_num')
assert set(labels)==set(D['excluded_polynomials'])
def poly(z):
 q=fmpq_mpoly(z,B.context).to_dict();n=max(m[0]for m in q);return fmpq_poly([q.get((j,),0)for j in range(n+1)])
u=fmpq_poly([0,1]);z=u**3;out=[]
for coeff in D['remaining_q_exclusion_factors']:
 deg=len(coeff)-1;M=sum((c*(1-z)**(3*j)*z**(deg-j)for j,c in enumerate(coeff)),fmpq_poly([]));bad=[];counts={}
 for p,cats in labels.items():
  g=poly(p).gcd(M)
  if g.degree()>0:
   bad.append({'polynomial':p,'categories':sorted(cats),'gcd_degree':g.degree()})
   for cat in cats:counts[cat]=counts.get(cat,0)+1
 out.append({'q_factor':coeff,'q_degree':deg,'bad_categories':counts,'conditions':bad});print('QFACTOR',deg,coeff,'CATEGORIES',counts,flush=True)
rep={'status':'EXACT_REMAINING_Q_FACTOR_SOURCE_AUDIT','polynomial_count':len(labels),'records':out};Path('work/3734_remaining_condition_origins.json').write_text(json.dumps(rep,indent=2)+'\n')
