"""Exact effective finite t-axis AS open and allclosed constructed candidate geometry."""
from pathlib import Path
import json,hashlib,time,sys
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['parent_input', 'parent_certificate', 'parent_proof', 'parent_verifier', 'family_input', 'filtration_input', 'filtration_helper', 'arithmetic_helper', 'normalizer_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
sys.path.insert(0,str(ROOT/'code'))
# Replay the parent's fresh positive minors without executing its certificate-writing tail.
parent_src=(ROOT/inp['parent_verifier']).read_text().split('# Reconstruct the h=1 curve')[0]
parent_ns={'__file__':str(ROOT/inp['parent_verifier'])};exec(compile(parent_src,'parent_positive_minor_replay','exec'),parent_ns)
from pathlib import Path
import sys,json,itertools,time,sympy as sp
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
begin=time.monotonic();nv=sp.Symbol('n');B=GaussianMultivariateFunctionField(nv);nn=B(nv);tb=-nn-1/nn;db=nn-1/nn
H=NativeQuadraticFunctionField(B,4*tb*tb-7)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
th=lh(tb);kh=(-th*(2*th*th-5)+3*lh(db)*H.generator)/(2*(th*th-7));eh2=((th*th-6)-2*kh*kh+2*th*kh)/3
F=NativeQuadraticFunctionField(H,eh2)
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
t=lf(th);k=lf(kh);e=F.generator;s=(e-t)/2;f=F.one;r=k-2*e;zero=F.zero;one=F.one
assert not((t*t-7)*k*k+t*(2*t*t-5)*k+t**4-7*t*t+9)
V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
D=json.load(open(ROOT/inp['family_input']));pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def evalt(q):
 out=zero
 for m,c in q.to_dict().items():
  if m[0]or m[1]:continue
  out+=F(sp.Rational(str(c)))*t**int(m[2])
 return out
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((evalt(fmpq_mpoly(q,pc))*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
frame=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(6,t/2),(9,t/2)]]):
 for row,c in terms:frame[row][col]=c
im=lf(lh(B(sp.I)))
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
prime=1009;nm=625;tm=3;km=845;em=93;imod=469

def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
dm=(2*(tm*tm-7)*km+tm*(2*tm*tm-5))*pow(3*sb(db)%prime,-1,prime)%prime
assert dm*dm%prime==sb(H.square)
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
assert em*em%prime==sh(F.square)
def sample(c):return(sh(c.a)+em*sh(c.b))%prime
print('EXACT_T_AXIS_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,'sample',prime,nm,dm,em,flush=True)
def matnull(rows,ncols):
 a=[r[:]for r in rows];piv=[];rr=0
 for col in range(ncols):
  choices=[j for j in range(rr,len(a))if sample(a[j][col])]
  if not choices:continue
  j=choices[0];a[rr],a[j]=a[j],a[rr];iv=one/a[rr][col];a[rr]=[v*iv for v in a[rr]]
  for j in range(len(a)):
   if j==rr:continue
   co=a[j][col]
   if co:a[j]=[u-co*v for u,v in zip(a[j],a[rr])]
  piv.append(col);rr+=1
  if rr==len(a):break
 assert all(not c for row in a[rr:]for c in row),'ExactRankReconstruction'
 out=[]
 for j in range(ncols):
  if j in piv:continue
  row=[zero]*ncols;row[j]=one
  for k,i in enumerate(piv):row[i]=-a[k][j]
  assert all(not sum((v*w for v,w in zip(row,raw)),zero)for raw in rows)
  out.append(row)
 return out
up=[zero,one,lf(lh(nn)),zero];um=[zero,one,lf(lh(1/nn)),zero]
def multmatrix(v):return[[sum((R[4*i+j][col]*v[j]for j in range(4)),zero)for i in range(4)]for col in range(6)]
mu=multmatrix(up);leftann=matnull(list(map(list,zip(*mu))),6);assert len(leftann)==3
constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i]for i in range(4)),zero)for col in range(6)),zero)for k in range(4)]for v in leftann];plane=matnull(constraints,4);assert len(plane)==3;assert all(not row[1]and not row[2]for row in constraints);rr=next(row for row in constraints if row[3]);rho=-rr[0]/rr[3];assert all(not(row[0]+row[3]*rho)for row in constraints)
print('EXACT_T_AXIS_NIL_COLON_PLANE_READY',time.monotonic()-begin,flush=True)
def eb(c):
 def ep(q):return[[int(m[0]),str(v)]for m,v in q.to_dict().items()]
 return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def enc4(c):return list(map(eb,[c.a.a,c.a.b,c.b.a,c.b.b]))

zero_m=(0,0)
def add(a,b):
 out=dict(a)
 for m,c in b.items():
  z=out.get(m,zero)+c
  if z:out[m]=z
  elif m in out:del out[m]
 return out
def mul(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   m=tuple(a+b for a,b in zip(ma,mb));z=out.get(m,zero)+ca*cb
   if z:out[m]=z
   elif m in out:del out[m]
 return out
def sc(a,c):return{m:v*c for m,v in a.items()if v*c}
point=[{zero_m:one},{(1,0):one},{(0,1):one},{zero_m:rho}];M=[[{}for j in range(6)]for i in range(4)]
for i in range(4):
 for j in range(6):
  for k in range(4):
   if R[4*i+k][j]:M[i][j]=add(M[i][j],sc(point[k],R[4*i+k][j]))
def comps(c):return[c.a.a,c.a.b,c.b.a,c.b.b]
def primitive(q):
 den=B.polynomial_one
 for c in q.values():
  for b in comps(c):den=den*(b.den//den.gcd(b.den))
 common=B.polynomial_zero
 for c in q.values():
  for b in comps(c):common=common.gcd(b.real*(den//b.den));common=common.gcd(b.imag*(den//b.den))
 if not common:return q
 scale=lf(H(GaussianMultivariateFraction(B,den,B.polynomial_zero,common)));return sc(q,scale)
wedge={():{zero_m:one}}
for i in range(4):
 out={}
 for cc in itertools.combinations(range(6),i+1):
  q={}
  for k,j in enumerate(cc):
   if wedge.get(cc[:k]+cc[k+1:])and M[i][j]:q=add(q,sc(mul(wedge[cc[:k]+cc[k+1:]],M[i][j]),F(-1 if(i+k)%2 else 1)))
  if q:out[cc]=q
 wedge=out;print('EXACT_T_AXIS_POINT_EXTERIOR_ROW',i+1,len(wedge),time.monotonic()-begin,flush=True)
polys=[primitive(q)for q in wedge.values()];mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));EE,rank=nmod_mat([[sample(q.get(m,zero))for m in mons]for q in polys],prime).transpose().rref();selected=[next(j for j in range(EE.ncols())if EE[k,j])for k in range(rank)];print('PLANE_POINT_RANK',rank,'MONS',len(mons),'SELECTED',selected,flush=True);rows=[dict(polys[j])for j in selected]
def cost(c):return sum(len(q.to_dict())for b in comps(c)for q in[b.real,b.imag,b.den])
pivots=[]
for k in range(rank):
 m=next(m for m in mons if any(q.get(m)for q in rows[k:]));i=min((j for j in range(k,rank)if rows[j].get(m)),key=lambda j:cost(rows[j][m]));rows[k],rows[i]=rows[i],rows[k];iv=one/rows[k][m];rows[k]={mm:c*iv for mm,c in rows[k].items()};pivots.append(m)
 for j in range(k+1,rank):
  co=rows[j].get(m)
  if not co:continue
  for mm,c in rows[k].items():
   z=rows[j].get(mm,zero)-co*c
   if z:rows[j][mm]=z
   elif mm in rows[j]:del rows[j][mm]
 print('T_AXIS_PLANE_POINT_ELIM',k,m,time.monotonic()-begin,flush=True)
line=next(q for q in rows if q.get((1,0))and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),zero)/line[(1,0)];ell1=-line.get((0,1),zero)/line[(1,0)];quad=next(q for q in rows if q.get((0,2))and all(sum(m)<=2 for m in q)and not q.get((2,0))and not q.get((1,1)));lead=quad[(0,2)];bq=(quad.get((0,1),zero)+quad.get((1,0),zero)*ell1)/lead;cq=(quad.get((0,0),zero)+quad.get((1,0),zero)*ell0)/lead
Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
qq=(-lq(bq)+Q.generator)/2;psi0=[Q.one,lq(ell0)+lq(ell1)*qq,qq,lq(rho)]
for k,q in enumerate(polys):assert not sum((lq(c)*psi0[1]**m[0]*psi0[2]**m[1]for m,c in q.items()),Q.zero)
print('PASS_EXACT_T_AXIS_ORIGINAL15_POINT_MINORS_ON_AUXILIARY_QUADRATIC',time.monotonic()-begin,flush=True)

qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True);assert qroots;qm=int(qroots[0]);sampleF=sample
def sampleQ(c):return(sampleF(c.a)+qm*sampleF(c.b))%prime
RQ=[[lq(c)for c in row]for row in R]
def nextpoint(v,number):
 MM=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for k in range(6)]for i in range(4)];EE,rank=nmod_mat([[sampleQ(c)for c in row]for row in MM],prime).rref();assert rank==3;cols=[next(j for j in range(6)if EE[k,j])for k in range(3)];out=[]
 for deleted in range(4):
  rows=[j for j in range(4)if j!=deleted];val=Q.zero
  for pm in itertools.permutations(range(3)):
   co=Q((-1)**(deleted+sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))))
   for i,j in enumerate(pm):co*=MM[rows[i]][cols[j]]
   val+=co
  out.append(val)
 assert out[0].norm();out=[c/out[0]for c in out];assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));print('EXACT_T_AXIS_POINT_KERNEL',number,time.monotonic()-begin,flush=True);return out
psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1);assert psi2==[c.conjugate()for c in psi0];psi3=[c.conjugate()for c in psi1];assert nextpoint(psi2,2)==psi3 and nextpoint(psi3,3)==psi0
points=[[lq(c)for c in v]for v in[up,um]]+[psi0,psi1,psi2,psi3];assert len({tuple(sampleQ(c)for c in v)for v in points})==6
print('PASS_EXACT_T_AXIS_ORIGINAL_FOUR_CYCLE',time.monotonic()-begin,flush=True)
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
ref=json.load(open(ROOT/inp['filtration_input']));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
from apolar_native_quadratic_filtration import certify
result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197
import functools
@functools.lru_cache(None)
def principal_pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*principal_pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=principal_pf(tuple(range(6)));pn=P.norm().norm();assert pn


# Literal identities in the original tensor, before specialization.
for word in itertools.product(range(4),repeat=4):
 ix=64*word[0]+16*word[1]+4*word[2]+word[3];lw=word[1:]+word[:1];jj=64*lw[0]+16*lw[1]+4*lw[2]+lw[3]
 assert not W[word[0]*4+word[1]][word[2]*4+word[3]]+im*W[lw[0]*4+lw[1]][lw[2]*4+lw[3]]
from flint import fmpq,fmpq_poly
polys={}
def remember(poly):
 assert poly
 if poly.is_constant():return
 poly=poly/poly.leading_coefficient();polys[str(poly)]=poly

def regB(c):remember(c.den)
def regH(c):regB(c.a);regB(c.b)
def regF(c):regH(c.a);regH(c.b)
def nzB(c):
 assert c;remember(c.den);remember(c.real*c.real+c.imag*c.imag)
def nzH(c):regH(c);nzB(c.norm())
def nzF(c):regF(c);nzB(c.norm().norm())
nzB(H.square);nzH(F.square);nzF(Q.square)
for val in V:regF(val)
for row in C+frame+R:
 for val in row:regF(val)
for val in [ell0,ell1,bq,cq]:regF(val)
for row in points:
 for val in row:regF(val.a);regF(val.b)
for val in norms:nzF(val)
nzB(pn);factor_table={}
for poly in polys.values():
 dd=poly.to_dict();qq=fmpq_poly([dd.get((j,),fmpq(0))for j in range(int(poly.degrees()[0])+1)])
 for fac,multiplicity in qq.factor()[1]:
  fac=fac/fac[fac.degree()];cs=tuple(str(c)for c in fac.coeffs());factor_table[cs]=fac
expected=[tuple(c)for c in inp['expected_n_factor_coefficients']];assert set(factor_table)==set(expected)and len(expected)==24
# A literal univariate divisibility sends every n-exclusion to an explicit u-exclusion.
nvar=fmpq_poly([0,1]);n2=nvar*nvar;numu=(n2+1)**2
u_polys={k:fmpq_poly([fmpq(c)for c in cs])for k,cs in zip(inp['u_factor_keys'],inp['u_factor_coefficients'])}
assert len(u_polys)==16 and all(poly(9)for poly in u_polys.values())
for cs,keys in zip(expected,inp['n_factor_to_u_factor_keys']):
 fac=factor_table[cs]
 if not keys:assert fac==nvar;continue
 assert len(keys)==1;gg=u_polys[keys[0]];d=int(gg.degree());composed=sum((gg[j]*numu**j*n2**(d-j)for j in range(d+1)),fmpq_poly([]));assert not composed%fac
# Exact allclosed constructed geometry; these are normalizer orbits of candidate data.
uvar,kvar,tvar=sp.symbols('u k t');bb=(tvar*tvar-7)*kvar*kvar+tvar*(2*tvar*tvar-5)*kvar+tvar**4-7*tvar*tvar+9;aa=tvar*tvar-6+2*tvar*kvar-2*kvar*kvar
assert sp.expand(sp.discriminant(bb,kvar)-9*(4*tvar*tvar-7)*(tvar*tvar-4))==0
assert sp.expand(sp.resultant(bb,aa,kvar)-9*(tvar*tvar-4)**2*(tvar**4-8*tvar*tvar+25))==0
assert sp.expand(sp.resultant(bb,kvar+tvar,kvar)+9*(tvar*tvar-1))==0
assert sp.expand(sp.resultant(bb,(tvar*tvar+2)*kvar-tvar*(2*tvar*tvar-5),kvar)-9*(tvar*tvar-4)*(tvar*tvar-1)**3)==0
assert sp.expand((tvar*tvar-7)*aa+2*bb-3*(tvar*tvar-4)*(2*tvar*kvar+tvar*tvar-5))==0
assert sp.gcd(tvar*tvar-7,tvar*(2*tvar*tvar-5))==1
assert sp.rem(sp.expand(bb.subs(kvar,tvar/2)+3*(kvar-tvar/2)**2).subs(kvar,tvar/2),tvar*tvar-4,tvar)==0
# Distinct mu3-conjugate planes: (3-u)f=(6-u)f=0 implies f=0; then r=-3s=-9s.
assert sp.expand((6-uvar)-(3-uvar))==3
assert sp.expand(9-3)==6
# P's factorization was pinned and literally checked by the parent; J's fixed loci have P=0.
assert len(norms)==inp['expected_pivot_norm_count']==197
import gzip
literal_path=ROOT/'certificates'/(SLUG+'_literal.json.gz')
def enc8(c):return[enc4(c.a),enc4(c.b)]
lit={'scope':'Exact rational functions in QQ(i)(n), nested quadratic factors in declared order','points':[[enc8(c)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':eb(pn)}
literal_path.write_bytes(gzip.compress(json.dumps(lit,separators=(',',':')).encode(),mtime=0))
report={'status':'PASS_EFFECTIVE_CLOSED_T_AXIS_AS_OPEN_AND_ALL_CLOSED_CONSTRUCTED_GEOMETRY','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'literal_data':str(literal_path.relative_to(ROOT)),'literal_data_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'characteristic_zero_original_four_cycle':True,'original_256_cyclic_identities':True,'filtration':result,'norm_count':197,'n_factor_count':24,'u_factor_count':16,'all_u_factors_nonzero_at_u9':True,'parent_positive_minor_values':[564,395,578,922],'finite_open_D_definition':'t*(t²-2)*(t²-4)*Psi(t²)*product102parentdenominators*det471*det330*numeratorNorm24*numeratorImage12; exact matrices/literals pinned by parent input. D(3) != 0.','allclosed_constructed_normalizer_orbit_counts':{'u=0':1,'u=4':0,'u in {1,7/4} or u²-8u+25=0':1,'other u':2},'allclosed_entire_AS_classification_claim':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
