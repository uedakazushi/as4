import json,sympy as s
from itertools import combinations
import os,shutil,subprocess,tempfile,resource,hashlib
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1]
x=s.Symbol('x');F=s.QQ.alg_field_from_poly(s.Poly(x**12-x**6+1,x),alias='xi');xi=F.unit;one=F.one;ii=xi**9;r=xi**4;om=r**6
assert ii*ii==-one and r**6+r**3+one==F.zero
D=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=[[s.Rational(v)for v in row]for row in D['kernel']];pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];ij=[(j,k)for j in range(12)for k in range(j+1,12)]

def candidate(exponent,sign):
 r=xi**(4*exponent);om=r**6
 q=(-om*r**2+F.convert(sign)*ii*(om**2-om)*r**8)/F.convert(4);t=-om*r**2-F.convert(2)*q;h=-r**2/(F.convert(3)*q)
 zz=[F.zero]*18
 for j in[0,12,16]:zz[j]=one
 zz[1]=om*r;zz[7]=om**2*r;zz[17]=r;zz[10]=q;zz[14]=om*q;zz[8]=t;zz[11]=om*t;zz[4]=zz[8]+zz[11];zz[5]=(-zz[8]-zz[10]+zz[11]+zz[14])/F.convert(3)
 C=[[F.zero for _ in range(12)]for _ in range(12)]
 for k,(a,b)in enumerate(ij):
  value=sum((F.convert(N[j][k])*zz[j]for j in range(18)),F.zero);C[a][b]=value;C[b][a]=-value
 CC=DomainMatrix(C,(12,12),F);Th=(CC.extract(list(range(6,12)),list(range(6)))*CC.extract(list(range(6)),list(range(6))).inv()).scalarmul(ii).to_list();R=[[F.zero]*6 for _ in range(16)]
 for j,(a,b)in enumerate(pairs):
  R[4*a+b][j]+=F.convert(s.Rational(1,2));R[4*b+a][j]+=F.convert(s.Rational(1,2))
  for k,(a,b)in enumerate(pairs):R[4*a+b][j]+=Th[k][j];R[4*b+a][j]-=Th[k][j]
 assert DomainMatrix(C,(12,12),F).rank()==6
 return C,R

def known(theta):
 ff=[F.zero]*27;terms={(0,1,0):F.one,(1,0,1):F.one,(2,1,0):F.one,(1,2,1):F.one,(2,1,2):F.one,(0,2,1):theta,(2,0,2):theta,(0,2,0):theta**2,(1,0,2):theta**2}
 for ww,c in terms.items():ff[9*ww[0]+3*ww[1]+ww[2]]=c
 nu=DomainMatrix([[F.zero,F.zero,theta],[F.one,F.zero,F.zero],[F.zero,F.one,F.zero]],(3,3),F);return ff,nu.inv().scalarmul(ii)
from itertools import permutations,product
T=[0,2,3];pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];Z=[[F.zero]*12 for _ in range(16)]
for j,(a,b)in enumerate(pairs):Z[4*a+b][j]=Z[4*b+a][j]=F.convert(s.Rational(1,2));Z[4*a+b][j+6]=ii;Z[4*b+a][j+6]=-ii
records=[]
for exponent in[1,2,4,5,7,8]:
 for sign in[1,-1]:
  C,R=candidate(exponent,sign)
  def w4(a,b,c,d):return sum((Z[4*a+b][j]*C[j][k]*Z[4*c+d][k]for j in range(12)for k in range(12)if Z[4*a+b][j]!=F.zero and Z[4*c+d][k]!=F.zero),F.zero)
  fc=[w4(1,T[a],T[b],T[c])for a,b,c in product(range(3),repeat=3)];cross=[0,3,4];L=DomainMatrix([[R[4*1+a][j]for j in cross]for a in T],(3,3),F);NN=DomainMatrix([[R[4*a+1][j]for j in cross]for a in T],(3,3),F);sc=(NN*L.inv()).scalarmul(-F.one)
  found=[]
  for label,theta in[('T14',(xi**4)**6),('T15',(xi**4)**12)]:
   fs,sig=known(theta)
   for perm in permutations(range(3)):
    ff=[F.zero]*27
    for ww in product(range(3),repeat=3):nn=tuple(perm[a]for a in ww);ff[9*nn[0]+3*nn[1]+nn[2]]=fs[9*ww[0]+3*ww[1]+ww[2]]
    if any((a==F.zero)!=(b==F.zero)for a,b in zip(ff,fc)):continue
    j=next(9*a+3*b+c for a,b,c in permutations(range(3))if ff[9*a+3*b+c]!=F.zero);cc=ff[j]/fc[j];aa=cc*fc[3]/ff[3];bb=cc*fc[10]/ff[10];ds=[aa,bb,F.one];scale=aa*bb*cc
    if not all(ff[9*a+3*b+c]*ds[a]*ds[b]*ds[c]==scale*fc[9*a+3*b+c]for a,b,c in product(range(3),repeat=3)):continue
    P=[[F.zero]*3 for _ in range(3)]
    for a in range(3):P[perm[a]][a]=ds[perm[a]]
    PD=DomainMatrix(P,(3,3),F);assert sc*PD==PD*sig
    # Check the full 6-dimensional relation space,not just the cubic map.
    RB=[[F.zero]*6 for _ in range(16)]
    for a,b in product(range(3),repeat=2):
     for j in range(3):RB[4*T[a]+T[b]][j]=fs[9*j+3*a+b]
    st=sig.to_list()
    for j in range(3):
     RB[4*1+T[j]][3+j]=F.one
     for a in range(3):RB[4*T[a]+1][3+j]=-st[a][j]
    P4=[[F.zero]*4 for _ in range(4)];P4[1][1]=F.one
    for a,b in product(range(3),repeat=2):P4[T[a]][T[b]]=P[a][b]
    PP=[[P4[a][c]*P4[b][d]for c,d in product(range(4),repeat=2)]for a,b in product(range(4),repeat=2)];RM=(DomainMatrix(PP,(16,16),F)*DomainMatrix(RB,(16,6),F)).to_list();SP=DomainMatrix([[RM[4*a+b][j]+RM[4*b+a][j]for j in range(6)]for a,b in pairs],(6,6),F)
    assert SP.det()!=F.zero and DomainMatrix(R,(16,6),F)*SP==DomainMatrix(RM,(16,6),F)
    found.append({'label':label,'permutation':perm})
  assert found;print('CANDIDATE',exponent,sign,'MAPS',found,flush=True);records.append({'exponent':exponent,'sign':sign,'maps':found})


# The only external proof step is an exact rational Groebner replay.
# A missing CAS is an error, never a skipped PASS.
z=s.symbols('z0:18');NQ=s.Matrix([[s.sympify(v)for v in row]for row in D['kernel']]);CS=s.zeros(12)
for value,(a,b)in zip(NQ.T*s.Matrix(z),ij):CS[a,b]=value;CS[b,a]=-value
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*CS[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for a,b in combinations(range(6),2):adj[a,b]=(-1)**(a+b)*pf([j for j in range(6)if j not in[a,b]]);adj[b,a]=-adj[a,b]
BS=CS[:6,6:];ES=(p*CS[6:,6:]+BS.T*adj*BS).applyfunc(s.expand);pure=[z[j]for j in[4,5,8,10,11,14]];pars=[z[j]for j in[1,7,17]];hh,gg=s.symbols('h g');su={zz:0 for zz in z};su.update({zz:zz for zz in pure+pars});su.update({z[j]:1 for j in[0,12,16]});qs=[]
for a,b in combinations(range(6),2):
 e=s.Poly(s.expand(4*ES[a,b].subs(su)),*(pure+pars))
 if e.is_zero:continue
 mon=s.prod(v**min(ex[(pure+pars).index(v)]for ex,co in e.terms())for v in pars);qs.append(s.cancel(e.as_expr()/mon))
qs +=[hh*p.subs(su)-1,gg*s.prod(pars)-1]
targets=[gg**2+gg+1,z[1]+z[7]+z[17],z[7]*gg-z[17],z[10]*gg-z[14],z[8]*gg-z[11],z[4]-z[8]-z[11],3*z[5]+z[8]+z[10]-z[11]-z[14],z[17]**3-gg**2,4*z[8]*z[10]+gg*z[17],z[8]+2*z[10]+gg*z[17]**2]
fmt=lambda e:str(e).replace('**','^');script='ring r=0,('+','.join(map(str,pure+pars+[hh,gg]))+'),dp;\nideal J='+','.join(map(fmt,qs))+';\nideal T='+','.join(map(fmt,targets))+';\nideal G=slimgb(J);\nif(size(G)<=1){ERROR("Triangle basis must be nonunit and nonzero");}\nif(reduce(poly(1),G)!=1){ERROR("Negative membership control failed");}\nideal ORIGINAL=reduce(J,G);\nfor(int kk=1;kk<=ncols(ORIGINAL);kk++){if(ORIGINAL[kk]!=0){ERROR("Original-generator reduction failed");}}\nideal RED=reduce(T,G);\nint ok=1;\nfor(int jj=1;jj<=ncols(RED);jj++){if(RED[jj]!=0){ok=0;}}\nif(ok==1){print("EXACT_GROEBNER_TARGETS_PASS");}\nquit;\n';
# Materialize actual newlines, not shell command interpolation.
(ROOT/'certificates/scalar_quarter_zero_commutator_triangle_elimination.sing').write_text(script)
singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular'
assert Path(singular).is_file(),'Singular 4.4.1 is required for the exact Groebner replay; see research/literature/SCALAR_QUARTER_TRIANGLE_VERIFICATION.md'
env=os.environ.copy();prefix=Path(singular).resolve().parent.parent;lib=prefix/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
version=subprocess.run([singular,'--dump-versiontuple'],env=env,text=True,capture_output=True,timeout=10).stdout.strip()
assert version.startswith('4.4.1'),version
def limits():resource.setrlimit(resource.RLIMIT_AS,(600*1024*1024,600*1024*1024))
with tempfile.TemporaryDirectory(prefix='as4-six-triangle-')as folder:
 path=Path(folder)/'necessary.sing';path.write_text(script);result=subprocess.run([singular,'-q',str(path)],env=env,text=True,capture_output=True,timeout=30,preexec_fn=limits)
 assert result.returncode==0 and 'EXACT_GROEBNER_TARGETS_PASS'in result.stdout and not any(line.lstrip().startswith('?')for line in result.stdout.splitlines()),result.stdout[-2000:]+result.stderr[-1000:]
assert json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_six_weights_nontriangle_certificate.json').read_text())['status']=='PASS'
assert json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_exceptional_type_e_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written;independent audit pending;novelty unsearched','scope':'Scalar +/-i,c0,four independent base points,at most six repeated multidegrees.','method':'Exact rational Singular SlimGB replay of the global inverse-parameter ideal;12 exact cyclotomic candidate-to-Ore isomorphisms.','singular_version':version,'groebner_script_sha256':hashlib.sha256(script.encode()).hexdigest(),'targets':list(map(str,targets)),'candidate_maps':records,'conclusion':'The six-weight complete directed triangle consists of precisely two nonisomorphic TypeE Ore algebras. At most six weights:quantum,B_m,H_alpha,E_omega,E_omega^2.','limitations':['The necessary elimination step is a replayed exact CAS algorithm,not an expanded ideal-membership multiplier certificate. Singular is an additional required dependency.','Seven or more weights,other base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_six_weights_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: exact global Groebner necessity,all12 explicit isomorphisms,and complete at-most-six classification')
