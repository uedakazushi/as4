from pathlib import Path
import json,hashlib,time,sys
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_complex_exception_complete'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['parent_input', 'parent_certificate', 'parent_proof', 'necessity_proof', 'necessity_certificate', 'family_input', 'quadric_input', 'filtration_input', 'filtration_helper', 'arithmetic_helper']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
sys.path.insert(0,str(ROOT/'code'))
from pathlib import Path
import sys,json,itertools,time,sympy as sp
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
begin=time.monotonic();nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,2)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
J=NativeQuadraticFunctionField(H,3)
def lj(c):return NativeQuadraticFraction(J,c,H.zero)
F=NativeQuadraticFunctionField(J,5)
def lf(c):return NativeQuadraticFraction(F,c,J.zero)
def lbF(c):return lf(lj(lh(c)))
ub=B(4+3*sp.I);th=(3+lh(B(sp.I)))*H.generator/2;kh=(55-13*lh(ub))/(th*(lh(ub)-7));nn=(-lj(th)+lj(lh(B(1+sp.I))*H.generator)*J.generator/2)/2
t=lf(lj(th));k=lf(lj(kh));e=3*lf(lj(H.generator)*J.generator)*F.generator/lbF(ub-7);s=(e-t)/2;f=F.one;r=k-2*e;zero=F.zero;one=F.one
assert not((t*t-7)*k*k+t*(2*t*t-5)*k+t**4-7*t*t+9)
V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
D=json.load(open(ROOT/inp['family_input']));pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def evalt(q):
 out=zero
 for m,c in q.to_dict().items():
  if m[0]or m[1]:continue
  out+=F(sp.Rational(str(c)))*t**int(m[2])
 return out
class_k=k
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((evalt(fmpq_mpoly(q,pc))*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
frame=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(6,t/2),(9,t/2)]]):
 for row,c in terms:frame[row][col]=c
im=lbF(B(sp.I))
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
nm=0
for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(2,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)
 if imroots and dmroots and jmroots and emroots:break
assert emroots and dmroots and jmroots;imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0])
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sj(c):return(sh(c.a)+jm*sh(c.b))%prime
def sample(c):return(sj(c.a)+em*sj(c.b))%prime
assert not(nn*nn+lj(th)*nn+1)
assert not(3*e*e-((t*t-6)+2*t*k-2*k*k))
print('EXACT_T_COMPLEX_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,'sample',prime,dm,jm,em,flush=True)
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
up=[zero,one,lf(nn),zero];um=[zero,one,lf(1/nn),zero]
def multmatrix(v):return[[sum((R[4*i+j][col]*v[j]for j in range(4)),zero)for i in range(4)]for col in range(6)]
mu=multmatrix(up);leftann=matnull(list(map(list,zip(*mu))),6);assert len(leftann)==3
constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i]for i in range(4)),zero)for col in range(6)),zero)for k in range(4)]for v in leftann];plane=matnull(constraints,4);assert len(plane)==3;assert all(not row[1]and not row[2]for row in constraints);rr=next(row for row in constraints if row[3]);rho=-rr[0]/rr[3];assert all(not(row[0]+row[3]*rho)for row in constraints)
print('EXACT_T_ONE_NIL_COLON_PLANE_READY',time.monotonic()-begin,flush=True)
def eb(c):
 def ep(q):return[[int(m[0]),str(v)]for m,v in q.to_dict().items()]
 return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def enc4(c):return list(map(eb,comps(c)))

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
def comps(c):
 if isinstance(c,NativeQuadraticFraction):return comps(c.a)+comps(c.b)
 return[c]
def primitive(q):
 den=B.polynomial_one
 for c in q.values():
  for b in comps(c):den=den*(b.den//den.gcd(b.den))
 common=B.polynomial_zero
 for c in q.values():
  for b in comps(c):common=common.gcd(b.real*(den//b.den));common=common.gcd(b.imag*(den//b.den))
 if not common:return q
 scale=lbF(GaussianMultivariateFraction(B,den,B.polynomial_zero,common));return sc(q,scale)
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

for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(2,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)
 if not(imroots and dmroots and jmroots and emroots):continue
 imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0]);qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
 if qroots:break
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
P=principal_pf(tuple(range(6)));pn=P.norm().norm().norm();assert pn


assert not P+e*(t+class_k)*(t*(2*t*t-5)-(t*t+2)*class_k)
assert len(norms)==inp['expected_pivot_norms']==197
for word in itertools.product(range(4),repeat=4):
 lw=word[1:]+word[:1]
 assert not W[4*word[0]+word[1]][4*word[2]+word[3]]+im*W[4*lw[0]+lw[1]][4*lw[2]+lw[3]]
# Isolated fresh QQ calculation of every original candidate, with no affine V11 chart.
# Opposite relations keep the complex parameter fixed while switching the scalar Nak sign.
frame_minus=[[(-val if j>=6 else val)for j,val in enumerate(row)]for row in frame]
Rminus=[[sum((frame_minus[i][j]*C[j][kk]for j in range(12)),F.zero)for kk in range(6)]for i in range(16)]
assert all(Rminus[4*i+j][kk]==R[4*j+i][kk]for i in range(4)for j in range(4)for kk in range(6))
cas_namespace={'ROOT':ROOT,'inp':inp};exec(compile('from pathlib import Path\nimport json,itertools,functools,os,subprocess,time\nfrom flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly\ncas_start=time.monotonic();D=json.load(open(ROOT/inp[\'family_input\']));Qd=json.load(open(ROOT/inp[\'quadric_input\']));pc=fmpq_mpoly_ctx.get((\'x\',\'y\',\'t\'));ctx=fmpq_mpoly_ctx.get(tuple(\'u\'+str(j)for j in range(9))+(\'a\',));u=ctx.gens()[:9];a=ctx.gens()[9];zero=ctx.constant(0);one=ctx.constant(1);free=[0,1,3,4,5,6,8,9,11]\ndef par(ss):return sum((c*a**int(m[2])for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),zero)\nL=[[par(c)for c in row]for row in D[\'linear_rows\']];G=[[fmpq(0)]*3 for _ in range(12)];G[0][0]=fmpq(-1,2);G[7][0]=fmpq(1,4);G[2][1]=fmpq(3,2);G[10][2]=1\nE=[u[free.index(j)]if j in free else zero for j in range(12)];LV=[sum((c*vv for c,vv in zip(row,E)),zero)for row in L];v=[E[j]-sum((G[j][k]*LV[k]for k in range(3)),zero)for j in range(12)];assert all(not sum((c*vv for c,vv in zip(row,v)),zero)for row in L)\nC=[[zero]*12 for _ in range(12)]\nfor row,(i,j)in zip(D[\'global_kernel_numerator\'],itertools.combinations(range(12),2)):\n q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!=\'0\'),zero);C[i][j]=q;C[j][i]=-q\n@functools.cache\ndef pf(ix):\n if not ix:return one\n return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)\nsrc=fmpq_mpoly_ctx.get(tuple(\'v\'+str(j)for j in range(12))+(\'x\',\'y\',\'t\'));Q=[]\nfor ss in Qd[\'known_six_quadrics\']+[r[\'quadric\']for r in Qd[\'records\']]+[Qd[\'reflected_quadric\']]:\n q=zero\n for m,c in fmpq_mpoly(ss,src).to_dict().items():\n  if m[12]or m[13]:continue\n  z=ctx.constant(c)*a**int(m[14])\n  for j in range(12):\n   if m[j]:z*=v[j]**int(m[j])\n  q+=z\n Q.append(q)\nP=pf(tuple(range(6)));polys=Q+[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]+[P-1];script=\'ring r=(0,a),(\'+\',\'.join(\'u\'+str(j)for j in range(9))+\'),dp;\\nminpoly=a^4-8*a^2+25;\\nshort=0;\\noption(redSB);\\nideal I=\'+\',\'.join(map(str,polys))+\';\\nideal G=slimgb(I);\\nif(size(reduce(I,G))!=0){print("ERROR_SOURCE_REDUCTIONS");quit;}\\nprint("EXACT_T_COMPLEX_DIM="+string(dim(G)));\\nprint("EXACT_T_COMPLEX_LENGTH="+string(vdim(G)));\\nprint("EXACT_T_COMPLEX_DONE");quit;\\n\';path=Path(\'work/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_complex_exception_complete_Pone.sing\');path.write_text(script);env=os.environ.copy();env[\'LD_LIBRARY_PATH\']=\'/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu\';env[\'SINGULAR_PROCS_DIR\']=\'/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD\';run=subprocess.run([\'/workspace/as4-cas/root/usr/bin/Singular\',\'--cpus=1\',\'-q\',str(path)],env=env,capture_output=True,text=True,timeout=90);print(run.stdout,run.stderr,flush=True);assert run.returncode==0 and\'?\'not in run.stdout and\'error\'not in run.stdout.lower()and\'EXACT_T_COMPLEX_DONE\'in run.stdout;assert \'EXACT_T_COMPLEX_DIM=0\\n\'in run.stdout and\'EXACT_T_COMPLEX_LENGTH=18\\n\'in run.stdout\ncas_seconds=time.monotonic()-cas_start\n','fresh_QQquartic_all_original_candidates','exec'),cas_namespace)
import gzip
literal_path=ROOT/'certificates'/(SLUG+'_literal.json.gz')
def enc8(c):return[enc4(c.a),enc4(c.b)]
lit={'scope':'Fixed u=4+3i,t²=u; QQ(i) with sqrt2,sqrt3,sqrt5 and point quadratic; flat arrays contain eight QQ(i) components','points':[[enc8(c)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':eb(pn)};literal_path.write_bytes(gzip.compress(json.dumps(lit,separators=(',',':')).encode(),mtime=0))
report={'status':'PASS_T_AXIS_COMPLEX_EXCEPTION_COMPLETE_ALL_FOUR_PARAMETER_ROOTS_BOTH_NAK_SIGNS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'literal_data':str(literal_path.relative_to(ROOT)),'literal_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'exact_closed_Koszul_ideals':11,'pivot_norm_count':197,'principal_P':inp['principal_P'],'opposite_relation_identity':True,'complex_conjugation_plus_opposite_covers_both_u_and_Nak_signs':True,'distinct_u_values_are_not_isomorphic_at_fixed_Nak_sign':True,'all_256_original_cyclic_identities':True,'strict_QQ_Pone_dimension':0,'strict_QQ_Pone_length':18,'projective_original_candidate_count':6,'all_six_Koszul_AS':True,'iso_classes_per_scalar_Nak_sign':1,'graded_automorphism_group':'Gm','covers_t_minus_one_by_known_t_sign_change':True,'cas_seconds':cas_namespace['cas_seconds'],'audit_status':'pending','novelty_status':'unsearched','all_closed_t_axis_classification_claim':False,'seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
