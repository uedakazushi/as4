"""Exact finite Koszul filtration and effective closed-parameter open on the constructed x axis."""
from pathlib import Path
import sys,json,itertools,time,sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_two_filtration_degree14_open'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','seed_filtration_input','filtration_proof','prior_classification_proof','prior_classification_certificate']:
 assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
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
prime=1009;hm=2;imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);km=4
# Gaussian base and two native quadratic embeddings; all exact equalities stay in QQ(i)(h).
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(hm,m[0],prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+km*sb(c.b))%prime
for candidate_prime in sp.primerange(1009,2000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0])
 roots=sp.sqrt_mod(sh(F.square),prime,all_roots=True)
 if roots:break
assert roots;fm=int(roots[0])
def sample(c):return(sh(c.a)+fm*sh(c.b))%prime
print('SAMPLE',prime,hm,imod,km,fm,flush=True)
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
up=[zero,one,im,zero];um=[zero,one,-im,zero]
def multmatrix(v):return[[sum((R[4*i+j][col]*v[j]for j in range(4)),zero)for i in range(4)]for col in range(6)]
mu=multmatrix(up);leftann=matnull(list(map(list,zip(*mu))),6);assert len(leftann)==3
constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i]for i in range(4)),zero)for col in range(6)),zero)for k in range(4)]for v in leftann];plane=matnull(constraints,4);assert len(plane)==3;assert all(not row[1]and not row[2]for row in constraints);rr=next(row for row in constraints if row[3]);rho=-rr[0]/rr[3];assert all(not(row[0]+row[3]*rho)for row in constraints)
print('EXACT_AXIS_NIL_COLON_PLANE_READY',time.monotonic()-begin,flush=True)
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
 wedge=out;print('EXACT_AXIS_POINT_EXTERIOR_ROW',i+1,len(wedge),time.monotonic()-begin,flush=True)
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
 print('AXIS_PLANE_POINT_ELIM',k,m,time.monotonic()-begin,flush=True)
line=next(q for q in rows if q.get((1,0))and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),zero)/line[(1,0)];ell1=-line.get((0,1),zero)/line[(1,0)];quad=next(q for q in rows if q.get((0,2))and all(sum(m)<=2 for m in q)and not q.get((2,0))and not q.get((1,1)));lead=quad[(0,2)];bq=(quad.get((0,1),zero)+quad.get((1,0),zero)*ell1)/lead;cq=(quad.get((0,0),zero)+quad.get((1,0),zero)*ell0)/lead
Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
qq=(-lq(bq)+Q.generator)/2;psi0=[Q.one,lq(ell0)+lq(ell1)*qq,qq,lq(rho)]
for k,q in enumerate(polys):assert not sum((lq(c)*psi0[1]**m[0]*psi0[2]**m[1]for m,c in q.items()),Q.zero)
print('PASS_EXACT_AXIS_ORIGINAL15_POINT_MINORS_ON_AUXILIARY_QUADRATIC',time.monotonic()-begin,flush=True)

# Find an embedding to select minors only; every identity is checked over the exact tower.
hm=1;found=False
for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);kroots=sp.sqrt_mod(-5,prime,all_roots=True)
 for kval in kroots:
  km=int(kval)
  try:fmroots=sp.sqrt_mod(sh(F.square),prime,all_roots=True)
  except ValueError:continue
  for fval in fmroots:
   fm=int(fval)
   try:qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
   except ValueError:continue
   if qroots:found=True;break
  if found:break
 if found:break
assert found
assert qroots;qm=int(qroots[0]);sampleF=sample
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
 assert out[0].norm();out=[c/out[0]for c in out];assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));print('EXACT_AXIS_POINT_KERNEL',number,time.monotonic()-begin,flush=True);return out
psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1);assert psi2==[c.conjugate()for c in psi0];psi3=[c.conjugate()for c in psi1];assert nextpoint(psi2,2)==psi3 and nextpoint(psi3,3)==psi0
points=[[lq(c)for c in v]for v in[up,um]]+[psi0,psi1,psi2,psi3];assert len({tuple(sampleQ(c)for c in v)for v in points})==6
print('PASS_EXACT_AXIS_ORIGINAL_FOUR_CYCLE',time.monotonic()-begin,flush=True)
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
ref=json.loads((ROOT/inp['seed_filtration_input']).read_text());subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
from apolar_native_quadratic_filtration import certify
result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']),pivot_priority=inp['pivot_priority']);norms=result.pop('pivot_norms');assert len(norms)==197
import functools
@functools.lru_cache(None)
def principal_pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*principal_pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=principal_pf(tuple(range(6)));pn=P.norm().norm();assert pn
# Finite norm to QQ(i)(h); multiplying numerators and denominators gives a uniform exclusion polynomial.
excluded={}
def remember(poly):
 assert poly
 if poly.is_constant():return
 q=poly/poly.leading_coefficient();excluded[str(q)]=int(q.degrees()[0])
def regular_base(c):remember(c.den)
def regular_H(c):
 regular_base(c.a);regular_base(c.b)
def regular_F(c):
 regular_H(c.a);regular_H(c.b)
def regular_Q(c):
 regular_F(c.a);regular_F(c.b)
for value in [H.square]:
 regular_base(value);remember(value.real*value.real+value.imag*value.imag)
for value in [F.square]:
 regular_H(value);n=value.norm();remember(n.den);remember(n.real*n.real+n.imag*n.imag)
for value in [Q.square]:
 regular_F(value);n=value.norm().norm();remember(n.den);remember(n.real*n.real+n.imag*n.imag)
for value in [2*hh**3+1,4*hh**3+1,8*hh**9+36*hh**6+36*hh**3+9]:
 remember(value.real)
regular_H(f2den)
n=f2den.norm();remember(n.real*n.real+n.imag*n.imag)
for value in V:regular_F(value)
for row in C+frame+R+W:
 for value in row:regular_F(value)
for row in points:
 for value in row:regular_Q(value)
for nn in norms+[P]:
 value=nn.norm().norm();assert value
 remember(value.den);remember(value.real*value.real+value.imag*value.imag)
# Factor the finite h exclusions, then project their zero set by exact cubic norms.
from flint import fmpz_poly,fmpq_poly
import math
h_factors={}
for z in excluded:
 q=fmpq_mpoly(z,B.context);dc=q.to_dict();n=max(m[0]for m in dc);den=math.lcm(*[int(c.denominator)for c in dc.values()]);qz=fmpz_poly([int(dc.get((k,),0)*den)for k in range(n+1)]);unit,ff=qz.factor()
 for v,e in ff:
  if v[v.degree()]<0:v=-v
  h_factors[str(v)]=[int(c)for c in v.coeffs()]
PX=fmpz_poly([0,1]);Pzero=fmpz_poly([]);Pone=fmpz_poly([1]);columns=[[Pone,Pzero,Pzero]]
for j in range(max(len(v)for v in h_factors.values())+2):
 a,b,c=columns[-1];columns.append([c,a-PX*c,b])
def determinant3(A):
 out=Pzero
 for pm in itertools.permutations(range(3)):
  q=Pone
  for i,j in enumerate(pm):q*=A[i][j]
  out+=(-1)**sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))*q
 return out
x_factors={};norm_records=[]
for cc in h_factors.values():
 M=[[Pzero for j in range(3)]for i in range(3)]
 for j in range(3):
  for k,c in enumerate(cc):
   for i in range(3):M[i][j]+=c*columns[k+j][i]
 n=determinant3(M);assert n;unit,ff=n.factor()
 for v,e in ff:
  if v[v.degree()]<0:v=-v
  x_factors[str(v)]=[int(c)for c in v.coeffs()]
 norm_records.append({'h_coefficients':cc,'norm_x_coefficients':[int(c)for c in n.coeffs()]})
x_factors['4*x^3+27']=[27,0,0,4]
# Normalize keys by coefficient vectors, so the cubic discriminant is not duplicated.
x_factors={tuple(v):v for v in x_factors.values()};x_degree=sum(len(v)-1 for v in x_factors.values())
assert len(x_factors)==inp['expected_alternative_x_factor_count'] and x_degree==inp['expected_alternative_x_exclusion_degree']
# A localization-product inverse modulo an old bad factor proves that its every root is covered by the second open.
prior=json.loads((ROOT/inp['prior_classification_certificate']).read_text());oldq=prior['remaining_invariant_exclusion_factors'];assert sum(len(v)-1 for v in oldq)==96
kept=[];removed=[];unit_records=[];common_records=[]
for j,v in enumerate(oldq):
 M=fmpq_poly([v[k//3]if k%3==0 else 0 for k in range(3*(len(v)-1)+1)]);res=fmpq_poly([1])
 for u in x_factors.values():res=(res*fmpq_poly(u))%M
 g,a,b=res.xgcd(M)
 if g.degree()==0:
  assert g==fmpq_poly([1]);iv=a%M;assert(res*iv)%M==fmpq_poly([1]);removed.append(v);unit_records.append({'old_factor_index':j,'q_factor_coefficients':v,'new_x_exclusion_product_residue':[str(c)for c in res.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
 else:kept.append(v);common_records.append({'old_factor_index':j,'gcd_coefficients':[str(c)for c in g.coeffs()]})
assert kept==inp['expected_remaining_q_factors'];assert len(kept)==6 and sum(len(v)-1 for v in kept)==inp['expected_invariant_exclusion_degree'];assert sum(len(v)-1 for v in removed)==82
assert all(v[0]for v in kept)
for qvalue in[0,sp.Rational(-343,8),sp.Rational(-125,6)]:assert all(sum(sp.Integer(c)*qvalue**j for j,c in enumerate(v))for v in kept)
def enc8(c):return[enc4(c.a),enc4(c.b)]
report={'status':'PASS_EXACT_TWO_KOSZUL_OPENS_INVARIANT_EXCEPTION_DEGREE14','scope':inp['scope'],'embedding':[prime,hm,imod,km,fm,qm],'principal_Pf_norm':eb(pn),'points':[[enc8(c)for c in v]for v in points],'filtration':result,'pivot_norms':[enc4(c)for c in norms],'excluded_polynomials':sorted(excluded),'excluded_polynomial_count':len(excluded),'excluded_max_degree':max(excluded.values()),'h_irreducible_factor_coefficients':list(h_factors.values()),'cubic_norm_records':norm_records,'x_exclusion_factor_coefficients':list(x_factors.values()),'x_exclusion_factor_count':len(x_factors),'squarefree_x_exclusion_degree':x_degree,'remaining_q_exclusion_factors':kept,'invariant_exclusion_degree':14,'removed_q_degree':82,'removed_q_factor_coefficients':removed,'localization_unit_records':unit_records,'common_factor_records':common_records,'seconds':time.monotonic()-begin};report.update(pivot_order='reversed',sample_h=1,input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),proof_status='proof_written',audit_status='pending',novelty_status='unsearched',limitations=['The finite excluded set is not classified.','No ambient candidate exhaustion or full AS4 classification.','Independent audit and novelty remain open.']);(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_EXACT_TWO_KOSZUL_OPENS_INVARIANT_EXCEPTION_DEGREE14',time.monotonic()-begin,flush=True)
