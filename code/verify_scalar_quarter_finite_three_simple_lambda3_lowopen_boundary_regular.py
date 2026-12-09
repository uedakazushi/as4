"""Both entire point-chart boundary curves: uniform AS4 by regular rank gcds."""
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
from exact_univariate_regular_rank import verify_rank_by_minor_gcd
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
report=certify(w,F,sample,prime,spaces,points,table,13,coordinate_data=coordinate_data);norms=report.pop('pivot_norms');witnesses=[]
def check(name,matrix,rank):
 witness=verify_rank_by_minor_gcd(matrix,rank,K,Gfield,Gpoly,name,sample=modbase,prime=prime);witnesses.append(witness)
def left_rows(point):return[[sum((point[k]*R[4*j+k][col]for k in range(4)),K.zero)for col in range(6)]for j in range(4)]
def right_rows(point):return[[sum((point[k]*R[4*k+j][col]for k in range(4)),K.zero)for col in range(6)]for j in range(4)]
aa0=[K.one,K.zero,K.zero,K.zero];bb0=[K.zero,K.one,K.zero,K.zero]
for name,point in [('p',ppoint),('q',qpoint),('r',rpoint),('s',spoint),('a',aa0),('b',bb0)]:check(name+'_left',left_rows(point),3);check(name+'_right',right_rows(point),3)
space0={'M1':[ppoint,bb0],'M2':[aa0,qpoint],'M3':[rpoint,bb0],'N1':[ppoint,bb0,aa0],'N2':[aa0,qpoint,rpoint],'N3':[aa0,qpoint,spoint],'N4':[bb0,rpoint,spoint],'V_from_N1':[ppoint,bb0,aa0,qpoint]}
for name,rows in space0.items():check(name+'_degree1',rows,len(rows))
for name,rows in space0.items():
 if name=='V_from_N1':continue
 check(name+'_degree2',sum([left_rows(point)for point in rows],[]),5 if name.startswith('M')else 6)
# Conjugating coefficients and taking the opposite transfers the full proof
# to r=i,T=-i*n. Check the entire normalized top tensor, not only samples.
wminus=w;cache.clear();ecache.clear();rv=K.from_sympy(s.I);tv=-K.from_sympy(s.I)*N;wplus=list(map(restrict,source['quadratic_W_field']));Rplus=[[restrict(co)for co in row]for row in source['quadratic_relations_field']]
def conjugate(co):return GaussianMultivariateFraction(K,co.real,-co.imag,co.den,False)
reverse=lambda word:4*(word%4)+word//4
assert all(not(wplus[16*j+k]-conjugate(wminus[16*reverse(j)+reverse(k)]))for j in range(16)for k in range(16))
assert all(not(Rplus[word][col]-conjugate(R[reverse(word)][col]))for word in range(16)for col in range(6))
Z=source['model']['frame'];Pword=s.Matrix(16,16,lambda j,k:int(j==reverse(k)));assert(Pword*Z.conjugate()-Z).applyfunc(s.expand)==s.zeros(16,12)
report.update(status='PASS',scope='Everyphysicalparameteronbothpoint-chartcurvesr=-i,T=i*sandr=i,T=-i*sisKoszulAS4;alloriginalq0limitsincluded.',base_minus='n*(n+1)*(n+i)*(n+1+i)!=0',base_plus='n*(n+1)*(n-i)*(n+1-i)!=0',all_input_and_global_basis_coefficients_regular=True,rank_gcd_witnesses=witnesses,all_ideal_component_ranks_constant=True,opposite_plus_coefficient_conjugation_all256checked=True,all96original_relation_coefficients_transferred=True,frame_opposite_conjugation_all_coefficients_checked=True,elapsed_seconds=time.monotonic()-start,limitations=['Wholelowopenqchartintegrationandglobalclassificationremainseparate.','Independent audit pending;novelty unsearched;finite-three30/31.'])
(Path(__file__).resolve().parents[1]/'certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_boundary_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('BOUNDARY_BOTH_WHOLE_CURVES_REGULAR_BY_RANK_GCD_SPREADING_PASS',time.monotonic()-start,flush=True)
