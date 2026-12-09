"""Exact finite Koszul filtration and effective closed-parameter open on the constructed x axis."""
from pathlib import Path
import sys,json,itertools,time,sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_x_cube_minus_343_over_8_constructed_AS'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','seed_filtration_input','filtration_proof','open_proof','etale_inverse','open_certificate']:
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

assert inp['prior_x_exclusion_factors']==json.loads((ROOT/inp['open_certificate']).read_text())['x_exclusion_factor_coefficients']
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
from flint import fmpq,fmpq_poly
oldH,oldF=H,F
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),oldF.zero)for k in range(12)]for i in range(16)]
W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),oldF.zero)for j in range(16)]for i in range(16)]
import functools
@functools.lru_cache(None)
def pf(ix):
 if not ix:return oldF.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),oldF.zero)
P=pf(tuple(range(6)))
def absolute_norm(c):
 while isinstance(c,NativeQuadraticFraction):c=c.norm()
 return c
results=[]
for kind in ['h2','quadratic_h']:
 Base2=B if kind=='h2'else NativeQuadraticFunctionField(B,B(2))
 hvalue=B(2)if kind=='h2'else -Base2.one+Base2.generator/2
 def special_base(c):
  def ev(q):return sum((Base2(B(sp.Rational(str(co))))*hvalue**m[0]for m,co in q.to_dict().items()),Base2.zero)
  de=ev(c.den);assert absolute_norm(de);return(ev(c.real)+Base2(B(sp.I))*ev(c.imag))/de
 H2=NativeQuadraticFunctionField(Base2,special_base(oldH.square))
 def sh2(c):return NativeQuadraticFraction(H2,special_base(c.a),special_base(c.b))
 F2=NativeQuadraticFunctionField(H2,sh2(oldF.square))
 def sf2(c):return NativeQuadraticFraction(F2,sh2(c.a),sh2(c.b))
 def decodebase(c):
  def ev(q):return sum((Base2(B(sp.Rational(str(v))))*hvalue**e for e,v in q),Base2.zero)
  de=ev(c['den']);assert absolute_norm(de);return(ev(c['real'])+Base2(B(sp.I))*ev(c['imag']))/de
 def df2(c):
  a,b,c,d=map(decodebase,c);return NativeQuadraticFraction(F2,NativeQuadraticFraction(H2,a,b),NativeQuadraticFraction(H2,c,d))
 bpsi,cpsi=[df2(inp['auxiliary_quadratic'][k])for k in ['b','c']]
 Q2=NativeQuadraticFunctionField(F2,bpsi*bpsi-4*cpsi)
 for label,co in [('k_square',H2.square),('f_square',F2.square),('aux_square',Q2.square),('P',sf2(P)),('s',sf2(s)),('f',sf2(f))]:
  print('CLOSED_MODEL_NONZERO_NORM',kind,label,bool(absolute_norm(co)),flush=True)
  if label not in ['aux_square','f_square','f']:assert absolute_norm(co)
 def dq2(c):return NativeQuadraticFraction(Q2,df2(c[0]),df2(c[1]))
 points=[[dq2(c)for c in row]for row in inp['points']]
 # Native quadratic embeddings require explicit lifts between adjacent levels.
 bq2=NativeQuadraticFraction(Q2,bpsi,F2.zero);cq2=NativeQuadraticFraction(Q2,cpsi,F2.zero)
 assert not(points[2][2]**2+bq2*points[2][2]+cq2)
 wd=[NativeQuadraticFraction(Q2,sf2(c),F2.zero)for row in W for c in row]
 for co in [special_base(2*hh**3+1),special_base(8*hh**9+36*hh**6+36*hh**3+9)]:assert absolute_norm(co)
 if kind=='h2':assert absolute_norm(F2.square)
 else:assert F2.square and not absolute_norm(F2.square)
 for trial_prime in sp.primerange(1009,10000):
  if trial_prime%4!=1:continue
  prime=int(trial_prime);imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0])
  if kind=='quadratic_h':
   roots=sp.sqrt_mod(2,prime,all_roots=True)
   if not roots:continue
   base_mod=int(roots[0])
  def sg(c):return sb(c)if kind=='h2'else(sb(c.a)+base_mod*sb(c.b))%prime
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
  if not absolute_norm(n):raise NonUnitPivotError('Global construction norm zero')
 ref=json.loads((ROOT/inp['seed_filtration_input']).read_text());subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 result=certify(wd,Q2,sample2,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True)
 norms=result.pop('pivot_norms');assert len(norms)==197;results.append({'model':kind,'constructed_geometric_point_count':4 if kind=='h2'else 6,'constructed_scheme_length':4 if kind=='h2'else 8,'filtration':result,'verified_global_unit_norm_count':len(norms)})
 print('PASS_ALL_CONSTRUCTION_BRANCHES',kind,time.monotonic()-begin,flush=True)
# The two low factors account for the complete mu3 orbit of x=-7/2.
removed=[[7,2],[49,-14,4]];assert all(v in inp['prior_x_exclusion_factors']for v in removed)
remaining=[v for v in inp['prior_x_exclusion_factors']if v not in removed];assert sum(len(v)-1 for v in remaining)==inp['expected_new_exclusion_degree']
assert fmpq_poly(removed[0])*fmpq_poly(removed[1])==fmpq_poly([343,0,0,8])
report={'status':'PASS_CONSTRUCTED_LENGTH12_TEN_DISTINCT_CLOSED_AS_AT_X_CUBE_MINUS343_OVER8','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'models':results,'removed_x_factors':removed,'remaining_x_exclusion_factors':remaining,'new_squarefree_exclusion_degree':291,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-begin,'limitations':['Constructed candidates only; no ambient classification at these projections.','Remaining exceptional set still unclassified.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
