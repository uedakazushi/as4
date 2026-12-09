"""WIP: r=-i,T=i*s one-parameter point-chart boundary; no all-fiber claim yet."""
import sys,json,time,sympy as s
from pathlib import Path
from itertools import combinations,permutations
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
start=time.monotonic();source=build_family(True);rpar,spar,TT=source['quadratic_parameters'];old=s.QQ_I.frac_field(rpar,spar);n=s.Symbol('n');K=GaussianMultivariateFunctionField(n);N=K.from_sympy(n);rv=K.from_sympy(-s.I);tv=K.from_sympy(s.I)*N;cache={};ecache={}
def coefficient(co):
 if co in cache:return cache[co]
 def polynomial(pp):
  out=K.zero
  for mon,c in pp.terms():out+=K.from_sympy(old.domain.to_sympy(c))*rv**mon[0]*N**mon[1]
  return out
 value=polynomial(co.numer)/polynomial(co.denom);cache[co]=value;return value
def restrict(co):
 if co in ecache:return ecache[co]
 value=K.zero
 for c in co.rep.to_list():value=value*tv+coefficient(c)
 ecache[co]=value;return value
w=list(map(restrict,source['quadratic_W_field']));R=[[restrict(co)for co in row]for row in source['quadratic_relations_field']];AA=restrict(source['quadratic_odd_scale_squared']);PP=restrict(source['quadratic_PfSS_over_odd_scale']);assert AA and PP
prime=73;ii=27;sample_n=2

def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(sample_n,mon[0],prime)for mon,co in pp.to_dict().items())%prime

def modbase(co):return(modpoly(co.real)+ii*modpoly(co.imag))*pow(modpoly(co.den),-1,prime)%prime

def det(M):
 out=K.zero
 for perm in permutations(range(len(M))):
  term=K.one
  for j,k in enumerate(perm):term*=M[j][k]
  if sum(perm[i]>perm[j]for i in range(len(M))for j in range(i+1,len(M)))%2:term=-term
  out+=term
 return out

def ann(point):
 M=[[sum((point[k]*R[4*j+k][col]for k in range(4)),K.zero)for j in range(4)]for col in range(6)];rows=next(rows for rows in combinations(range(6),3)if nmod_mat([[modbase(M[j][k])for k in range(4)]for j in rows],prime).rank()==3)
 point=[(-1 if col%2 else 1)*det([[M[j][k]for k in range(4)if k!=col]for j in rows])for col in range(4)];assert any(point);assert all(not sum((M[j][k]*point[k]for k in range(4)),K.zero)for j in range(6));index=3 if point[3]else next(k for k in range(4)if point[k]);return[co/point[index]for co in point]
rpoint=[K.one,K.one,K.zero,K.zero];qpoint=ann(rpoint);ppoint=ann(qpoint);spoint=ann(ppoint);last=ann(spoint);assert all(not(a-b)for a,b in zip(last,rpoint))
for name,point in [('p',ppoint),('q',qpoint),('r',rpoint),('s',spoint)]:print('BOUNDARY_EXACT_POINT',name,[s.factor(K.to_sympy(co),extension=s.I)for co in point],flush=True)
F=NativeQuadraticFunctionField(K,K.zero);p,qp,r,sp=[[F(co)for co in row]for row in(ppoint,qpoint,rpoint,spoint)];aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero];points=[p,qp,r,sp,aa,bb]
def sample(co):assert not co.b;return modbase(co.a)
spaces={0:[],1:[p],2:[qp],3:[r],4:[sp],5:[aa],6:[p,bb],7:[aa,qp],8:[r,bb],9:[p,bb,aa],10:[aa,qp,r],11:[aa,qp,sp],12:[bb,r,sp],13:[[F(int(i==j))for j in range(4)]for i in range(4)]}
table={1:(0,0,4),2:(0,1,1),3:(0,2,2),4:(0,3,3),5:(0,4,5),6:(1,5,6),7:(5,1,6),8:(3,5,8),9:(6,4,10),10:(7,2,11),11:(7,3,12),12:(8,3,9),13:(9,1,13)}
from scalar_quarter_finite_three_simple_lambda3_apolar_basis import build_symmetric_apolar_basis
Gfield=s.QQ_I.frac_field(n);Gpoly=Gfield.field.ring.from_expr(n*(n+1)*(n+s.I)*(n+1+s.I));unit_norms=[]
def polyunit(pp):
 if not pp:return False
 while pp.degree()>0:
  common=pp.gcd(Gpoly)
  if common.degree()==0:return False
  pp=pp.exquo(common)
 return True
def regular(co):
 value=K.to_fraction_field(Gfield,co);assert polyunit(value.denom),('Nonregularcoefficient',s.factor(Gfield.to_sympy(value),extension=s.I))
def unit(co):
 value=K.to_fraction_field(Gfield,co);assert polyunit(value.numer) and polyunit(value.denom),('Nonunitnorm',s.factor(Gfield.to_sympy(value),extension=s.I));unit_norms.append(s.sstr(s.factor(Gfield.to_sympy(value),extension=s.I)))
for co in w+sum(R,[]):regular(co)
for row in(ppoint,qpoint,rpoint,spoint):
 for co in row:regular(co)
unit(AA);unit(PP)
coordinate_data=build_symmetric_apolar_basis(w,K,AA,PP)
for rows in coordinate_data['coordinates'].values():
 for row in rows:
  for co in row:regular(co)
for reps in coordinate_data['representatives'].values():
 for row in reps:
  for co in row.values():regular(co)
print('BOUNDARY_COMPLEX_BASE_ALL_INPUT_UNITS_PASS',time.monotonic()-start,flush=True)
report=certify(w,F,sample,prime,spaces,points,table,13,unit_callback=unit,coordinate_data=coordinate_data);norms=report.pop('pivot_norms');report.update(status='PASS',scope='Alls(s+1)(s+i)(s+1+i)!=0boundaryr=-i,T=i*sisKoszulAS4via13allunitcolons;othercurveandfullclassificationintegrationseparate.',all_original_coefficients_regular=True,all_pivot_norms_units=True,unit_norms=sorted(set(unit_norms)),elapsed_seconds=time.monotonic()-start)
Path('work/1626_lambda3_boundary_global_basis_uniform_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('BOUNDARY_WHOLE_CURVE_UNIFORM_THIRTEEN_COLONS_PASS',time.monotonic()-start,flush=True)
