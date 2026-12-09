import sys,json,time,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
start=time.monotonic();source=build_family(True);F=source['quadratic_field'];r,z,T=source['quadratic_parameters'];old=s.QQ_I.frac_field(r,z);R,S,X=[F.from_sympy(v)for v in(r,z,T)];e=R-S-1
simple=S*e**3*(R-X-S+1)*(X-1)*(X-e)/(2*(S+1)**2*(R-S)**3);assert not(simple-source['quadratic_PfSS_over_odd_scale']);assert not((X+e)*(X-e)-2*(S+1)*(R-S));print('FULL_SURFACE_PFAFFIAN_DOMAIN_FACTORIZATION_PASS',flush=True)
q=(R+X)/(S+1);assert not((q*(S+1)+(S-1)/q)/2-R);assert not((q*(S+1)-(S-1)/q)/2-X)
D=q*(S+1)-F.from_sympy(s.I)*(S-1);Db=q*(S+1)+F.from_sympy(s.I)*(S-1)
assert not((q+F.from_sympy(s.I))*D/(2*q)-(R+F.from_sympy(s.I)))
assert not((q-F.from_sympy(s.I))*D/(2*q)-(X-F.from_sympy(s.I)*S))
assert not((q-F.from_sympy(s.I))*Db/(2*q)-(R-F.from_sympy(s.I)))
assert not((q+F.from_sympy(s.I))*Db/(2*q)-(X+F.from_sympy(s.I)*S))
# Full generator-transposition action on all fifteen canonical coordinates.
Dmod=source['model'];v=Dmod['symbols'];actions=json.loads(Path('certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_isomorphism_certificate.json').read_text())['all_twelve_exact_actions'];ab=next(a for a in actions if a['permutation']==[1,0,2]and a['d_sign']==1);loc=dict(zip(map(str,v),v));coords=source['quadratic_coordinates_over_scale'];odd={2,3,4,5,7,8,9,10,13};cache={};Rnew=F.one/R;Snew=-S/R;Xnew=X/R

def coefficient(co):
 if co in cache:return cache[co]
 def polynomial(pp):
  out=F.zero
  for mon,a in pp.terms():out+=F.from_sympy(old.domain.to_sympy(a))*Rnew**mon[0]*Snew**mon[1]
  return out
 value=polynomial(co.numer)/polynomial(co.denom);cache[co]=value;return value

def image(co):
 out=F.zero
 for cc in co.rep.to_list():out=out*Xnew+coefficient(cc)
 return out
checks=0
for j,text in enumerate(ab['coordinates']):
 pp=s.Poly(s.sympify(text,locals=loc),*v,domain=s.QQ);out=F.zero
 for mon,a in pp.terms():
  assert sum(mon)==1;idx=next(k for k,power in enumerate(mon)if power);assert(idx in odd)==(j in odd);out+=F.from_sympy(a)*coords[idx]
 if j not in odd:out/=R
 assert not(out-image(coords[j])),j;checks+=1
assert not(image(source['quadratic_odd_scale_squared'])-source['quadratic_odd_scale_squared']/R**2)
assert not(image(source['quadratic_PfSS_over_odd_scale'])-source['quadratic_PfSS_over_odd_scale']/R**2)
print('FULL_SURFACE_INVOLUTION_ALL15_AND_SCALE_PFAFFIAN_PASS',checks,time.monotonic()-start,flush=True)
Path('work/1629_lambda3_lowopen_surface_domain_and_involution_report.json').write_text(json.dumps({'status':'PASS','scope':'ExplicitfullsurfacecandidatePfSSnonzerodomainandall15generatorinvolutionidentities;wholefiberregularitydependsonotherverifiers.','surface':'T²=r²-s²+1','domain':'r*s*(s+1)*(r-s)*(r-s-1)*(T-1)*(r-T-s+1)!=0','PfSS_over_odd_scale':'s*(r-s-1)^3*(r-T-s+1)*(T-1)*(T-r+s+1)/(2*(s+1)^2*(r-s)^3)','all_15_coordinate_involution_checks':checks,'scale_and_Pfaffian_involution_checked':True,'qchart_boundary':'q0=>s1,T=-r;involutiongivesqprime=-1;PfSSdomainexcludesr=+-1there','point_chart_boundary':'D0=>r=-i,T=i*s or r=i,T=-i*s;allfourfactoridentitieschecked','elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
