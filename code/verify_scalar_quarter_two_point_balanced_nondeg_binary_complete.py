"""Entire closed binary projection classification, using proved generic and closed lemmas.

Recomputes all new uniform minor norms, their gcds, and coefficient-ring audits.
Previously proved generic flag containments/upper ranks and the ten closed-fiber
classifications are explicit SHA-pinned theorem dependencies, not replayed here.
General x*a²+y*a*c corrections and the global classification remain open.
"""
import sys,json,gzip,time,hashlib,runpy,itertools
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from flint import fmpq,fmpq_poly,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic()
ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False})
B,H,F,t,f=[ns[n]for n in ['B','H','F','t','f']]
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open';ip=ROOT/'research_inputs'/(SLUG+'.json.gz');data=json.loads(gzip.decompress(ip.read_bytes()))
def polynomial(pp):return B.context.from_dict({(e,):fmpq(c)for e,c in pp})
def base(co):return GaussianMultivariateFraction(B,polynomial(co['real']),polynomial(co['imag']),polynomial(co['den']),False)
def field4(co):
 a,b,c,d=map(base,co);return NativeQuadraticFraction(F,NativeQuadraticFraction(H,a,b),NativeQuadraticFraction(H,c,d))
G=NativeQuadraticFunctionField(F,F(B(t*t-4)))
def lift4(c):return NativeQuadraticFraction(G,c,F.zero)
def field8(co):return NativeQuadraticFraction(G,field4(co[:4]),field4(co[4:]))
rho=NativeQuadraticFraction(G,field4(data['rho'][0]),field4(data['rho'][1]));pd=data['point_quadratic'];ell0,ell1,bq,cq=[field8(pd[n])for n in ['ell0','ell1','b','c']]
Q=NativeQuadraticFunctionField(G,bq*bq-4*cq);assert Q.square
def lift8(c):return NativeQuadraticFraction(Q,c,G.zero)
def field16(co):return NativeQuadraticFraction(Q,field8(co[0]),field8(co[1]))
points=[[field16(c)for c in row]for row in data['points']];assert len(points)==6
zeta=(-G(B(t))+G.generator)/2;nil=[[G.zero,G.one,lift4(f)*zeta,G.zero],[G.zero,G.one,lift4(f)*zeta.conjugate(),G.zero]]
assert points[:2]==[[lift8(c)for c in row]for row in nil]
q=(-lift8(bq)+Q.generator)/2
assert points[2]==[Q.one,lift8(ell0)+lift8(ell1)*q,q,lift8(rho)]
assert points[4]==[c.conjugate()for c in points[2]]and points[5]==[c.conjugate()for c in points[3]]
assert points[3][3]==lift8(rho.conjugate())

wd=[lift8(lift4(c))for c in ns["descended"]]
pd=data
family=ns
TT=t*t;low_expr=t*(TT-1)*(TT-2)*(TT-4)*(4*TT-7)*(TT-7)*(TT*TT-25*TT+36)*(625*TT*TT-3074*TT+7921)*(TT*TT-8*TT+25)*(TT*TT-4*TT+9)*(TT*TT-20*TT+28)
def upoly(poly):
 dd=poly.to_dict();size=max((int(m[0])for m in dd),default=0)+1;out=[fmpq(0)]*size
 for m,c in dd.items():out[int(m[0])]=c
 return fmpq_poly(out)
LOW=upoly(B(low_expr).real)
def monic(poly):return poly/poly[poly.degree()]if poly else poly
def strip_low(poly):
 while poly and poly.degree()>0:
  common=poly.gcd(LOW)
  if common.degree()==0:break
  quotient,remainder=divmod(poly,common);assert not remainder;poly=quotient
 return monic(poly)
def enc(poly):return[str(poly[j])for j in range(poly.degree()+1)]if poly else[]
def norm_polynomial(co,depth=4):
 for step in range(depth):co=co.norm()
 assert co
 if co.imag:num=upoly(co.real*co.real+co.imag*co.imag);den=upoly(co.den*co.den)
 else:num=upoly(co.real);den=upoly(co.den)
 common=num.gcd(den);num,rn=divmod(num,common);den,rd=divmod(den,common);assert not rn and not rd
 assert strip_low(den).degree()==0,('UnexpectedNormDenominator',den.degree())
 return monic(num),monic(den)
def determinant(mm,field=Q):
 size=len(mm);left=[list(row)for row in mm];det=field.one
 for col in range(size):
  choice=next((j for j in range(col,size)if left[j][col]and left[j][col].norm()),None)
  if choice is None:return field.zero
  if choice!=col:left[col],left[choice]=left[choice],left[col];det=-det
  pivot=left[col][col];det*=pivot
  for row in range(col+1,size):
   if not left[row][col]:continue
   co=left[row][col]/pivot;left[row][col]=field.zero
   for j in range(col+1,size):left[row][j]-=co*left[col][j]
 return det
def raw_ideal(label_id,degree_id):
 if degree_id==1:
  raw_rows=[points[j]for j in subsets[label_id]];ncols=4
 else:
  if degree_id==2:
   suffix_maps=[[(1,1),(4,1)],[(3,1),(12,1)],[(7,1),(13,1)],[(11,1),(14,1)],[(15,1)],[(5,1)]]
   target=[[sum((wd[16*word+k]*co for k,co in selection),Q.zero)for selection in suffix_maps]for word in range(16)];ncols=6
  else:
   ncols=4**(4-degree_id);target=[wd[word*ncols:(word+1)*ncols]for word in range(4**degree_id)]
  raw_rows=[]
  for pid in subsets[label_id]:
   generator=points[pid]
   for word in range(4**(degree_id-1)):
    raw_rows.append([sum((generator[k]*target[4*word+k][col]for k in range(4)if generator[k]),Q.zero)for col in range(ncols)])
 return raw_rows,ncols

SLUG='scalar_quarter_two_point_balanced_nondeg_binary_complete'
ip=ROOT/'research_inputs'/(SLUG+'.json.gz');witness=json.loads(gzip.decompress(ip.read_bytes()))
for filename,digest in witness['proved_dependencies'].items():
 assert hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()==digest,filename
ref=json.loads((ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open_certificate.json').read_text())
assert ref['status']=='PASS' and ref['input_sha256']==hashlib.sha256((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()).hexdigest()
subsets={int(j):ids for j,ids in pd['ideal_point_subsets'].items()}
LOW=upoly(B(low_expr).real)
assert enc(LOW)==witness['regular_ring']['LOW_coefficients_ascending']
rank_results=[]
for case in witness['raw_ideal_ranks']:
 label_id=case['label'];degree_id=case['degree'];raw_rows,ncols=raw_ideal(label_id,degree_id)
 assert [len(raw_rows),ncols]==case['shape']
 assert case['expected_generic_rank']==ref['filtration']['ideal_dimensions'][str(label_id)][degree_id]
 running=None
 for rec in case['trials']:
  rows=rec['selected_rows'];cols=rec['selected_columns'];assert len(rows)==len(cols)==case['expected_generic_rank']
  num,den=norm_polynomial(determinant([[raw_rows[i][j]for j in cols]for i in rows]))
  extra=strip_low(num);running=extra if running is None else monic(running.gcd(extra))
  assert enc(num)==rec['norm_numerator'] and enc(den)==rec['norm_denominator']
  assert enc(extra)==rec['norm_extra_after_LOW'] and enc(running)==rec['running_extra_gcd']
 assert running.degree()==0
 rank_results.append({'label':label_id,'degree':degree_id,'rank':case['expected_generic_rank'],'exact_minors':len(case['trials']),'extra_gcd':'1'})
 print('PASS_UNIFORM_RAW_IDEAL_RANK',label_id,degree_id,'SECONDS',time.monotonic()-start,flush=True)
# Literal subset and conjugation reductions supply the remaining Hilbert entries.
assert points[4]==[c.conjugate()for c in points[2]] and points[5]==[c.conjugate()for c in points[3]]
assert all(points[j][0]==Q.one for j in range(2,6))
for big,small in [(36,22),(22,8),(23,13),(25,8),(31,15)]:assert set(subsets[small])<=set(subsets[big])
for I,(J,p,Targ) in ref['filtration']['colon_table'].items():
 ih=ref['filtration']['ideal_dimensions'][I];jh=ref['filtration']['ideal_dimensions'][str(J)];th=ref['filtration']['ideal_dimensions'][str(Targ)]
 assert ih[1]-jh[1]==1 and set(subsets.get(J,[]))<=set(subsets[int(I)])
 for j in range(4):assert th[j]==ref['filtration']['dimensions'][j]-ih[j+1]+jh[j+1]
 assert th[4]==1

def components(co):
 if hasattr(co,'F'):return components(co.a)+components(co.b)
 return[co]
seen=set();checked=0
values=list(wd)+[co for row in points for co in row]+[H.square,F.square,G.square,Q.square,ns['f'],ns['g'],ns['mu'],ns['lambdaF']]
values += [ns['function']('v'+str(j),ns['old']['v'+str(j)])for j in [0,4,7]]+[ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z'])for j in [3,5,6,10]]
for co in values:
 for baseco in components(co):
  key=tuple((int(m[0]),str(c))for m,c in sorted(baseco.den.to_dict().items()))
  if key in seen:continue
  seen.add(key);assert strip_low(upoly(baseco.den)).degree()==0;checked+=1
print('RAW_INPUT_ALL_BASE_COEFFICIENT_DENOMINATORS_SUPPORTED_ON_LOW',checked,flush=True)
units={}
for name,co in [('eta_square',H.square),('r_square',F.square),('delta_square',G.square),('aux_square',Q.square),('cubic_f',ns['f']),('scaled_P',ns['P'].co[0]),('J_cubic_g',ns['g'])]:
 depth=0
 while hasattr(co,'F'):co=co.norm();depth+=1
 num=upoly(co.real*co.real+co.imag*co.imag)if co.imag else upoly(co.real);den=upoly(co.den*co.den)if co.imag else upoly(co.den);assert num and strip_low(num).degree()==0 and strip_low(den).degree()==0;units[name]={'norm_depth':depth,'norm_numerator_degree':num.degree(),'norm_denominator_degree':den.degree()};print('RAW_RING_NORM_UNIT_OFF_LOW',name,units[name],flush=True)
# The fixed symmetric extraction is an isomorphism on every diagonal transform of U6.
extract=s.zeros(6,16)
for row,indices in enumerate([[1,4],[3,12],[7,13],[11,14],[15],[5]]):
 for col in indices:extract[row,col]=1
q=s.Symbol('q',nonzero=True);weights=[0,-1,2,1];diag=s.diag(*[q**(weights[i]+weights[j])for i in range(4)for j in range(4)]);frame=ns['frame'];bridge=extract*diag*frame[:,:6];assert(bridge-s.diag(q**-1,q,1,q**3,q**2,q**-2)).applyfunc(s.expand)==s.zeros(6);assert(extract*diag*frame[:,6:]).applyfunc(s.expand)==s.zeros(6);assert s.simplify(bridge.det()-q**3)==0

assert checked==witness['regular_ring']['unique_input_base_denominators_checked']
assert units==witness['regular_ring']['unit_norms']

from functools import lru_cache
for name in ['t','B','H','F','mu','muH','r','lambdaF','N','PAIRS','function','old','new','f','M','g','S']:globals()[name]=family[name]
data=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz').read_bytes()));Fs={j:function('v'+str(j),old['v'+str(j)])for j in [0,4,7]};Gs={j:function('v'+str(j)+'Z',new['v'+str(j)+'Z'])for j in [3,5,6,10]}
def add(a,b):
 out=dict(a)
 for mon,c in b.items():
  co=out.get(mon,F.zero)+c
  if co:out[mon]=co
  elif mon in out:del out[mon]
 return out
def scale(a,c):
 out={}
 for m,v in a.items():
  co=v*c
  if co:out[m]=co
 return out
def mul(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   mon=tuple(x+y for x,y in zip(ma,mb));co=out.get(mon,F.zero)+ca*cb
   if co:out[mon]=co
   elif mon in out:del out[mon]
 return out
def pfaffians(C,nvars):
 zz=(0,)*nvars
 @lru_cache(None)
 def pf(ix):
  if not ix:return{zz:F.one}
  if len(ix)==2:return C[ix[0]][ix[1]]
  out={}
  for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),F(-1 if j%2==0 else 1)))
  return out
 return pf
def matrix(values):
 C=[[{}for j in range(12)]for i in range(12)]
 for row,(i,j)in zip(N,PAIRS):
  out={}
  for k,co in enumerate(row):
   if co:out=add(out,scale(values[k],F(B(co))))
  C[i][j]=out;C[j][i]=scale(out,-F.one)
 return C
zz=(0,0);values={1:{zz:(F.one-r)/4},2:{zz:lambdaF},8:{zz:(F.one+3*r)/8},9:{zz:mu},11:{(1,0):F.one}}
values.update({j:{(1,0):c}for j,c in Fs.items()});values.update({j:{(0,1):c}for j,c in Gs.items()})
pf2=pfaffians(matrix(values),2);P2=pf2(tuple(range(6)))
residual=[mul(P2,{(1,1):F.one,zz:-F.one}),mul(P2,{(3,0):F.one,zz:-f})]
maxdeg=max(sum(m)for q in residual for m in q);two=[]
for ix in itertools.combinations(range(12),8):
 q=pf2(ix)
 if not q:continue
 deg=max(map(sum,q));char=next(iter((a+2*b)%3 for a,b in q));assert all((a+2*b)%3==char for a,b in q)
 for a in range(maxdeg-deg+1):
  for b in range(maxdeg-deg-a+1):
   if(char+a+2*b)%3==0:two.append({(i+a,j+b):c for(i,j),c in q.items()})
mon2=sorted({m for q in two+residual for m in q});assert len(mon2)==10
functional={}
for a,b in mon2:assert(a-b)%3==0;functional[(a,b)]=f**((a-b)//3)
assert all(functional.values())
for h,q in enumerate(two+residual):
 assert not sum((c*functional[m]for m,c in q.items()),F.zero),('ExactLaurentEvaluation',h)

Pphi=sum((c*f**((a-b)//3)for(a,b),c in P2.items()),F.zero);assert Pphi*f==family['P'].co[0]
raw_rows=[[q.get(m,F.zero)for m in mon2]for q in two]
assert len(raw_rows)==witness['residual']['source_rows'] and [list(m)for m in mon2]==witness['residual']['monomials']
running=None
for rec in witness['residual']['trials']:
 rows=rec['rows'];cols=rec['columns'];assert len(rows)==len(cols)==9
 num,den=norm_polynomial(determinant([[raw_rows[i][j]for j in cols]for i in rows],F),2)
 extra=strip_low(num);running=extra if running is None else monic(running.gcd(extra))
 assert enc(num)==rec['norm_numerator'] and enc(den)==rec['norm_denominator']
 assert enc(extra)==rec['extra_norm'] and enc(running)==rec['running_extra_gcd']
assert running.degree()==0
print('PASS_UNIFORM_ORIGINAL_RESIDUAL_RANK_NINE',time.monotonic()-start,flush=True)

from sympy.polys.matrices import DomainMatrix as DM
record=json.loads((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_one_kernel.json').read_text());oldN=s.Matrix([[s.Rational(c)for c in row]for row in record['kernel']]);cert=json.loads((ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_one_complete_certificate.json').read_text());oldv=s.Matrix([s.sympify(c)for c in cert['representative_values']]);oldUpper=oldN*oldv;newN=s.Matrix(ns['N']).subs(ns['t'],1);free=ns['rec']['free'];K=s.QQ.algebraic_field(s.I,s.sqrt(6));NN=DM.from_Matrix(newN).convert_to(K);UU=DM.from_Matrix(oldUpper).convert_to(K);newv=NN.extract(free,range(12)).inv()*UU.extract(free,[0]);assert NN*newv==UU;v=[row[0]for row in newv.to_list()];D=3*v[1]+2*v[8];assert D;mu=v[9]/D;eta=(48*mu+18)/6;Y=eta

assert mu==K.zero and Y==K.convert(3)
closed={}
for tag in witness['closed_catalog_tags']:
 filename='certificates/scalar_quarter_two_point_balanced_nondeg_binary_'+tag+'_complete_certificate.json'
 cert=json.loads((ROOT/filename).read_text());assert cert['status']=='PASS';closed[tag]={'status':'PASS','dependency_sha256':witness['proved_dependencies'][filename]}
# Exact low-divisor coverage: each factor has its already-proved closed theorem.
z=s.Symbol('z');lowT=[z,z-1,z-2,z-4,4*z-7,z-7,z*z-25*z+36,625*z*z-3074*z+7921,z*z-8*z+25,z*z-4*z+9,z*z-20*z+28]
assert s.Poly(low_expr,t)==s.Poly(t*s.prod(q.subs(z,t*t)for q in lowT[1:]),t)
assert all(s.gcd(a,b)==1 for j,a in enumerate(lowT)for b in lowT[j+1:])
for T0,Y0 in [(4,0),(1,-3),(4+3*s.I,-15*s.I),(4-3*s.I,15*s.I)]:assert s.expand(Y0*Y0-T0*(T0-4)*(4*T0-7))==0
report={'status':'PASS','scope':'ENTIRE finite closed nondegenerate binary projection family Q=b²+c²+tbc, t²!=4, for each scalar Nakayama sign. General xa²+yac corrections and global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'uniform_rank_certificates':rank_results,'uniform_residual_rank':9,'uniform_residual_exact_minors':len(witness['residual']['trials']),'regular_ring_unique_denominators':checked,'regular_ring_unit_norms':units,'generic_flag_dependency_sha256':witness['proved_dependencies']['certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open_certificate.json'],'specialization_argument':'Finite locally free apolar algebra and constant ranks of all finite-flag ideals; generic colon containments extend in locally free quotients, and Hilbert-dimension equalities prove every closed colon equality. No infinite intersection of Tor opens.','closed_fiber_dependencies':closed,'T1_actual_kernel_alignment_Y':'3','full_isomorphism_parameters':'Y²=T(T−4)(4T−7), affine, excluding (4,0),(1,−3),(4+3i,−15i),(4−3i,+15i)','full_graded_Aut':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Global classification, general xa²+yac corrections, other strata and independent audits remain open.','Only graded automorphism groups; ordinary isomorphism existence uses Bell–Zhang.','Generic flag and closed-fiber results are explicit proved SHA-pinned dependencies, not replayed by this verifier.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_ENTIRE_CLOSED_BINARY_PROJECTION_CLASSIFICATION',time.monotonic()-start,flush=True)
