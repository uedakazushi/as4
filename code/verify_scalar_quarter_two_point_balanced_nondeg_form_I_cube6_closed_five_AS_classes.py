from pathlib import Path
import sys,json,itertools,time,sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_cube6_closed_five_AS_classes'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in ['family_input','family_proof','h_open_proof','h_open_certificate','isomorphism_proof','isomorphism_certificate','normalizer_proof','seed_filtration_input']:
 assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
begin=time.monotonic();hv=sp.Symbol('h');B=GaussianMultivariateFunctionField(hv);hh=B(hv);H=NativeQuadraticFunctionField(B,hh**3*(hh**3-6));kk=H.generator
ss=(-(6*H(hh)**6+11*H(hh)**3+3)+(2*H(hh)**3+1)*kk)/(8*H(hh)**9+36*H(hh)**6+36*H(hh)**3+9)
D=json.loads((ROOT/inp['family_input']).read_text());qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def evalq(q,vs,F):
 out=F.zero
 for m,c in q.to_dict().items():
  term=F(sp.Rational(str(c)))
  for v,e in zip(vs,m):
   if e:term*=v**e
  out+=term
 return out
q2=fmpq_mpoly(D['quadrics'][1],qc);f2num=H.zero;f2den=H.zero
for m,c in q2.to_dict().items():
 if m[3]or m[4]:continue
 term=H(sp.Rational(str(c)))*ss**m[0]*H(hh)**m[2]
 if m[1]==2:f2den+=term
 else:assert m[1]==0;f2num+=term
F=NativeQuadraticFunctionField(H,-f2num/f2den)
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
h=lf(H(hh));s=lf(ss);f=F.generator;x=1/h-h*h;zero=F.zero;one=F.one
assert all(not evalq(fmpq_mpoly(q,qc),[s,f,h,zero,zero],F)for q in D['quadrics'])
vals=[h,s,f,x,zero,zero];den=evalq(fmpq_mpoly(D['auxiliary_denominator'],ac),vals,F);uu,g,j=[evalq(fmpq_mpoly(q,ac),vals,F)/den for q in D['auxiliary_numerators']];V=[zero]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*(-2*h*s+uu);V[3]=-2*h*s-2*uu;V[6]=-uu;V[8]=h*uu;V[11]=one
for jj,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[evalq(fmpq_mpoly(q,pc),[x,zero,zero],F)for q in row];V[jj]=-sum((cs[k]*V[k]for k in range(12)if k!=jj),zero)/cs[jj]
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((evalq(fmpq_mpoly(q,pc),[x,zero,zero],F)*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
frame=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x)]]):
 for row,c in terms:frame[row][col]=c
im=lf(H(B(sp.I)))
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
print('EXACT_AXIS_QUADRICS_AND_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,flush=True)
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
aux=inp['auxiliary_quadratic'];bpsi,cpsi=[df(aux[k])for k in['b','c']];Q2=NativeQuadraticFunctionField(F2,bpsi*bpsi-4*cpsi)
D=inp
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
ref=json.loads((ROOT/inp['seed_filtration_input']).read_text());subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()};result=certify(wd,Q2,sample2,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms')
assert len(norms)==197
assert sh2(ss)==K.convert(sp.Rational(-5,57)) and F2.square==-K.convert(sp.Rational(23,3249))*alpha**2
import functools
@functools.lru_cache(None)
def pf(ix):
 if not ix:return oldF.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),oldF.zero)
assert absolute_norm(sf2(pf(tuple(range(6)))))
assert -(V[3]-2*V[6])/(2*V[4])==h
# All other h branches satisfy every original localization condition.
from flint import fmpq_poly
hc=fmpq_mpoly_ctx.get(('h',),ordering='lex');M=fmpq_poly([1,0,0,18,0,0,6]);source=json.loads((ROOT/inp['h_open_certificate']).read_text());unit_records=[]
for j,z in enumerate(source['excluded_polynomials']):
 dc=fmpq_mpoly(z,hc).to_dict();n=max(m[0]for m in dc);poly=fmpq_poly([dc.get((e,),0)for e in range(n+1)]);g,aa,bb=poly.xgcd(M);assert g==fmpq_poly([1]);r=poly%M;iv=aa%M;assert(r*iv)%M==fmpq_poly([1]);unit_records.append({'source_index':j,'residue':[str(c)for c in r.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
assert len(unit_records)==57 and M.gcd(M.derivative())==fmpq_poly([1])
Z=fmpq_poly([0,1]);assert 6*(1-Z)**3+125*Z==-(Z-6)*(6*Z**2+18*Z+1)
assert fmpq_poly([-6,0,0,1]).gcd(M)==fmpq_poly([1])
assert -4*sp.Rational(-125,6)-27==sp.Rational(169,3)
# Critical h has one s and two nonzero f; the other two h have two s and two nonzero f each.
assert inp['critical_point_count']==2 and inp['other_point_count']==2*2*2
assert(inp['critical_point_count']+inp['other_point_count'])//2==inp['graded_class_count']
axis=json.loads((ROOT/inp['isomorphism_certificate']).read_text());prior=axis['invariant_exclusion_factor_coefficients'];assert sum(len(v)-1 for v in prior)==97 and [125,6]in prior
remaining=[v for v in prior if v!=[125,6]];assert len(remaining)==15 and sum(len(v)-1 for v in remaining)==inp['expected_new_invariant_degree'];assert all(v[0]for v in remaining)
assert all(sum(sp.Integer(c)*sp.Rational(-125,6)**j for j,c in enumerate(v))!=0 for v in remaining)
A=fmpq_poly([0,1]);assert 15625*A**3-750*A-36==(25*A-6)*(625*A**2+150*A+6)
report={'status':'PASS_CUBE6_CLOSED_TEN_AS_POINTS_FIVE_CLASSES_AND_DEGREE96_OPEN','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'critical_algebraic_field_minpoly':[str(c)for c in K.mod.to_list()],'critical_s':'-5/57','critical_f_square_over_h_square':'-23/3249','critical_filtration':result,'critical_unit_norm_count':len(norms),'other_h_polynomial_coefficients':[1,0,0,18,0,0,6],'all_h_open_unit_records':unit_records,'geometric_point_count':10,'constructed_scheme_length':12,'graded_class_count':5,'all_graded_automorphism_groups':'Gm','critical_complete_invariants':inp['critical_invariants'],'invariant_h_cubic':'15625a³-750a-36=(25a-6)(625a²+150a+6)','remaining_invariant_exclusion_factors':remaining,'invariant_exclusion_degree':96,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Constructed axis family only; no ambient candidate exhaustion.','Remaining exceptional q values and full three-parameter classification remain open.'],'seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
