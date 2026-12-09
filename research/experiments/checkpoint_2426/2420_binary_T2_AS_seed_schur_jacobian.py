"""GF discovery of the P-unit local tangent at known constructed T2 AS tops."""
import sys,json,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});start=time.monotonic();results=[]
cases=[('control_t3',1000000181,3,986098705,296491852)]
for n in range(3205,6000):
 p=312*n+209
 if not s.isprime(p):continue
 im=int(s.sqrt_mod(-1,p,all_roots=True)[0]);tp=int(s.sqrt_mod(2,p,all_roots=True)[0]);ep=im*tp%p;T=2;A=-10;Bp=-2;mu=(-tp*Bp+6*ep)*pow(4*A,-1,p)%p;S=(T-4)*(T*T-8*T+10+4*tp*(T-8)*mu)*pow(2*A,-1,p)%p;roots=s.sqrt_mod(S,p,all_roots=True)
 if len(roots)!=2:continue
 cases.append(('T2_eta_plus',p,tp,ep,int(roots[0])));em=-ep%p;mu=(-tp*Bp+6*em)*pow(4*A,-1,p)%p;S=(T-4)*(T*T-8*T+10+4*tp*(T-8)*mu)*pow(2*A,-1,p)%p;roots=s.sqrt_mod(S,p,all_roots=True);assert len(roots)==2;cases.append(('T2_eta_minus',p,tp,em,int(roots[0])));break
assert len(cases)==3
for name,p,tp,em,rm in cases:
 im=int(s.sqrt_mod(-1,p,all_roots=True)[0])
 def sb(c):
  def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,p)*pow(tp,int(m[0]),p)for m,a in poly.to_dict().items())%p
  den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,p)%p
 def sh(c):return(sb(c.a)+em*sb(c.b))%p
 def sf(c):return(sh(c.a)+rm*sh(c.b))%p
 assert em*em%p==sb(ns['H'].square)and rm*rm%p==sh(ns['F'].square)
 ff=sf(ns['f']);assert ff and p%3==2;zz=pow(ff,pow(3,-1,p-1),p);assert zz**3%p==ff;v=[0]*12
 v[1]=(1-rm)*pow(4,-1,p)%p;v[2]=sf(ns['lambdaF']);v[8]=(1+3*rm)*pow(8,-1,p)%p;v[9]=sf(ns['mu']);v[11]=zz
 for j in [0,4,7]:v[j]=zz*sf(ns['function']('v'+str(j),ns['old']['v'+str(j)]))%p
 for j in [3,5,6,10]:v[j]=sf(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))*pow(zz,-1,p)%p
 assert(3*v[1]+2*v[8])%p==1
 def param(q):return sum(int(c.p)*pow(int(c.q),-1,p)*pow(tp,int(m[0]),p)for m,c in s.Poly(q,ns['t'],domain=s.QQ).terms())%p
 N=[[param(c)for c in row]for row in ns['N']];C=[[0]*12 for i in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):C[i][j]=sum(c*v for c,v in zip(row,v))%p;C[j][i]=-C[i][j]%p
 A=nmod_mat([row[:6]for row in C[:6]],p);B=nmod_mat([row[6:]for row in C[:6]],p);X=-A.inv()*B;U=nmod_mat(X.tolist()+[[int(i==j)for j in range(6)]for i in range(6)],p);assert all(not c for row in(nmod_mat(C,p)*U).tolist()for c in row);J=[[0]*12 for i in range(15)];pairs=list(itertools.combinations(range(6),2))
 for k in range(12):
  dC=[[0]*12 for i in range(12)]
  for row,(i,j)in zip(N,ns['PAIRS']):dC[i][j]=row[k];dC[j][i]=-row[k]%p
  derivative=U.transpose()*nmod_mat(dC,p)*U
  for i,(a,b)in enumerate(pairs):J[i][k]=int(derivative[a,b])
 rank=nmod_mat(J,p).rank();gauge=[0]*12;gauge[1]=3;gauge[8]=2;aug=nmod_mat(J+[gauge],p).rank();record={'case':name,'prime':p,'t':tp,'eta':em,'r':rm,'Z':zz,'rank_C':nmod_mat(C,p).rank(),'rank_SS':A.rank(),'original_schur_jacobian_rank':rank,'rank_with_D1_gauge':aug,'affine_D1_tangent_dimension':12-aug};results.append(record);print('GF_ONLY_P_UNIT_AS_SEED_TANGENT',record,'SECONDS',time.monotonic()-start,flush=True)
 if name=='control_t3':assert aug==12
Path('work/2420_binary_T2_AS_seed_schur_jacobian.json').write_text(json.dumps({'scope':'GF DISCOVERY ONLY; tangent rank is not reduced dimension or characteristiczero proof','results':results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
