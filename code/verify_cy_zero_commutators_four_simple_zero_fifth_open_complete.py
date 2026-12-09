"""Complete x5=0, p!=1 four-simple shared chart; audit and novelty pending."""
from pathlib import Path
import json,itertools
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_zero_commutators_four_simple_imaginary_boundary_complete import custom_filtration
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import quotient

def normals():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();p,r=s.symbols('p r');zeta=s.sqrt(3)*s.I
 zero={**dict.fromkeys(x,0),lam:1,g:s.Rational(1,8),x[0]:1,x[1]:1,x[2]:p,x[9]:r,x[14]:1/(16*(p-1)),x[19]:-1/(16*(p-1)),x[20]:p/(16*(p-1))}
 special={**dict.fromkeys(x,0),lam:2,g:s.Rational(3,8),x[0]:1,x[1]:1,x[2]:-2,x[10]:zeta/6,x[11]:zeta/6,x[15]:-zeta/12,x[16]:zeta/6,x[8]:zeta/4,x[14]:s.Rational(1,12),x[19]:s.Rational(1,12),x[20]:s.Rational(1,12)}
 for vals in [zero,special]:assert all(s.simplify(v.subs(vals,simultaneous=True))==0 for v in D)
 return zero,special

class ConstantLinear:
 def __init__(self,K):self.K=K
 def quotient(self,M):
  coords,free,piv=quotient(M.to_dod(),M.shape[1],self.K);C=DomainMatrix(coords,(M.shape[1],len(free)),self.K)
  return C,free,{'shape':M.shape,'rank':len(piv),'pivots':piv,'free':free}

def constant_filtration(R,K,edges):
 # Every entry is rational; the unused variable permits UnitLinear's common
 # fraction-field interface. No nonconstant pivot is permitted.
 linear=ConstantLinear(K);E,_,orth=linear.quotient(DomainMatrix.from_Matrix(R.T).convert_to(K));ee=E.to_dod();rels=[[(i//4,i%4,ee.get(i,{}).get(j,K.zero)) for i in range(16) if ee.get(i,{}).get(j,K.zero)] for j in range(10)]
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};hist={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  data={}
  for pre in range(dims[n-2]):
   for j,rel in enumerate(rels):
    row={}
    for i,k,c in rel:
     for jj,val in hist[n-1].get(4*pre+i,{}).items():row[4*jj+k]=row.get(4*jj+k,K.zero)+c*val
    row={j:v for j,v in row.items() if v}
    if row:data[10*pre+j]=row
  M=DomainMatrix(data,(10*dims[n-2],4*dims[n-1]),K);C,free,rep=linear.quotient(M);hist[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(rep)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in hist[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in [1,2,3]:
  M=s.Matrix([[K.to_sympy(evaluate(a+b).get(0,K.zero)) for b in bases[4-n]] for a in bases[n]]);det=M.det();assert det!=0;pairings.append({'degrees':[n,4-n],'matrix':str(M),'determinant':str(det)})
 ideals={};checks={};ireports={}
 for mask in [0,*edges]:
  ideals[mask]=[0];checks[mask]={};ireports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]];M=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K);C,free,rep=linear.quotient(M);checks[mask][n]=C;ideals[mask].append(rep['rank']);ireports[mask].append(rep)
  ideals[mask].append(0)
 for I,(J,KK,x) in edges.items():
  for y in range(4):
   if KK>>y&1:assert (DomainMatrix({0:evaluate((x,y))},(1,dims[2]),K)*checks[J][2]).is_zero_matrix
  for n in range(5):assert ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1]
 return {'ring':'QQ(sqrt(-3)); all pivots nonzero algebraic constants','dimensions':dims,'bases':{str(n):[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'orthogonal_relations':orth,'quotient_reports':reports,'Frobenius_pairings':pairings,'ideal_Hilbert_vectors':ideals,'ideal_reports':ireports,'colon_edges':edges}

def coverage(zero,special):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();initial={x[0]:1,x[1]:1,x[3]:0,x[4]:0,x[5]:0};p=x[2];q=x[10]
 base,eqs,trace=elimination(D,initial,lam,[p,q,x[6],x[7],x[8],x[9]],extra_units=[p-1]);K=s.QQ.frac_field(lam,p);lin=UnitLinear(K,[lam,lam+1,p-1])
 bz,ez,tz=elimination(D,{**initial,q:0},lam,[p,x[9]],extra_units=[p-1]);ez1=[s.cancel(e.subs(lam,1)) for e in ez];assert all(e==0 for e in ez1)
 assert any(not(s.cancel(e/(lam-1)).free_symbols-{lam,p}) and lin.isunit(K.from_sympy(s.cancel(e/(lam-1)))) for e in ez if e)
 vv={**zero,x[2]:s.symbols('p'),x[9]:s.symbols('r')};assert all(s.cancel(s.sympify(v).subs(vv,simultaneous=True)-vv.get(k,k))==0 for k,v in bz.items())
 # p0 is the first shared chart with x2'=1, x5'=0. Its completed classification
 # forces x15'=0; the displayed matrix gives x15'=q/lambda.
 lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;P=s.diag(1,1/lam,1/lam,1/lam)*s.eye(4)[:,(0,2,1,3)];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;sc=s.factor(2*(S*A*S.T)[0,5]);BP=(S*B.subs(base,simultaneous=True).subs(p,0)*KK.T/sc).applyfunc(s.cancel);rename={v:s.Symbol('src_'+str(v)) for v in x};xp=s.solve(list(B-BP.xreplace(rename)),x,dict=True)[0];xp={k:v.xreplace({vv:kk for kk,vv in rename.items()}) for k,v in xp.items()}
 assert xp[x[0]]==0 and xp[x[1]]==1 and xp[x[2]]==1 and xp[x[3]]==xp[x[4]]==xp[x[5]]==0
 assert s.cancel(xp[x[15]]/q) in [1/lam,-1/lam]
 # p,q nonzero: a residual is a unit times the following product.
 split=p*(-lam**2+16*q*x[8])*(-lam*q+lam*x[8]-q);L=s.QQ.frac_field(lam,p,q);ln=UnitLinear(L,[lam,lam+1,p-1]);ratios=[s.cancel(e/split) for e in eqs if e]
 assert any(not(v.free_symbols-{lam,p,q}) and ln.isunit(L.from_sympy(v)) for v in ratios)
 branches={};u=s.symbols('sat')
 for name,x8value,ll,q2 in [('A',lam**2/(16*q),s.Rational(1,2),-s.Rational(1,192)),('B',(lam+1)*q/lam,s.Integer(2),-s.Rational(1,12))]:
  es=[s.cancel(e.subs(x[8],x8value)) for e in eqs];small=[s.together(e).as_numer_denom()[0] for e in es if not(e.free_symbols & {x[6],x[7],x[9]})];sat=u*lam*(lam+1)*p*(p-1)*q-1;G=s.groebner(small+[sat],u,p,q,lam,domain=s.QQ);T=s.groebner([p+2,lam-ll,q*q-q2,sat],u,p,q,lam,domain=s.QQ);assert G==T
  zeta=s.sqrt(3)*s.I;qq=zeta/(24 if name=='A' else 6);sub={lam:ll,p:-2,q:qq,x[8]:x8value.subs({lam:ll,q:qq})};rest=[s.simplify(e.subs(sub,simultaneous=True)) for e in eqs];sol=s.solve(rest,[x[6],x[7],x[9]],dict=True);assert sol==[{x[6]:0,x[7]:0,x[9]:0}];sub.update(sol[0]);vals={**{k:s.simplify(s.sympify(v).subs(sub,simultaneous=True)) for k,v in base.items()},**sub};assert all(s.simplify(e.subs(vals,simultaneous=True))==0 for e in D)
  if name=='B':assert all(s.simplify(v-special[k])==0 for k,v in vals.items())
  branches[name]={'groebner_basis':list(map(str,G)),'normal':{str(k):str(v) for k,v in vals.items()},'remaining_solution':{str(k):str(v) for k,v in sol[0].items()}}
 return {'unit_elimination':trace,'q_zero_elimination':tz,'p_zero_transform':str(P),'p_zero_x15':str(xp[x[15]]),'q_nonzero_split':str(split),'branches':branches}

def actions(vals):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;z=s.symbols('z');B0=B.subs(vals,simultaneous=True).applyfunc(s.simplify);l0=vals[lam];g0=vals[g];rows=[]
 for perm in itertools.permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A.subs(lam,l0)*S.T;sc=s.factor(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);gp=s.cancel((KK*(C.subs(lam,l0)+g0*J)*KK.T/sc)[0,5]);BP=(S*B0*KK.T/sc).applyfunc(s.simplify);co=s.solve(list(B-BP),x,dict=True)[0];beta=co[x[1]];b0=co[x[0]]
  if beta==0 or b0==0:rows.append({'permutation':perm,'excluded':'x1_zero' if beta==0 else 'x0_zero','lambda_prime':str(lp),'g_prime':str(gp)});continue
  T=s.diag(1,z*beta/b0,z,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(T)).applyfunc(s.simplify);out=s.solve(list(B-BN),x,dict=True)[0];rows.append({'permutation':perm,'lambda_prime':str(lp),'g_prime':str(gp),'beta':str(s.factor(beta)),'b0':str(s.factor(b0)),'coefficients':{str(k):str(s.factor(v)) for k,v in out.items()}})
 return rows

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();zero,special=normals();p,r=s.symbols('p r');RR=R.subs(zero,simultaneous=True).applyfunc(s.cancel);K=s.QQ.frac_field(p,r);edges={1:(0,1,0),8:(0,8,3),3:(1,10,1),10:(8,3,1),7:(3,14,2),14:(10,7,2),15:(7,15,3)};reg=custom_filtration(RR,K,[p-1],edges);reg['ring']='QQ[p,r,(p-1)^-1]; pivots only units in this localization';lin=UnitLinear(K,[p-1])
 for pair in reg['Frobenius_pairings']:assert lin.isunit(K.from_sympy(s.factor(s.sympify(pair['determinant']))))
 print('ALL p!=1,r REGULAR',flush=True);KS=s.QQ.algebraic_field(s.sqrt(3)*s.I);RS=R.subs(special,simultaneous=True).applyfunc(s.simplify);regs=constant_filtration(RS,KS,{2:(0,2,1),6:(2,6,2),7:(6,7,0),15:(7,15,3)});print('SPECIAL REGULAR',flush=True)
 cover=coverage(zero,special);print('COVERAGE PASS',flush=True);az=actions(zero);asp=actions(special);z=s.symbols('z');good=[a for a in az if 'coefficients' in a];assert len(good)==4
 for a in good:
  co={s.Symbol(k):s.sympify(v) for k,v in a['coefficients'].items()};assert a['lambda_prime']=='1' and a['g_prime']=='1/8';assert co[x[2]]==p and co[x[5]]==0
  for k,v in zero.items():
   if k not in [lam,g,x[9]]:assert s.cancel(co[k]-v)==0
  assert s.cancel(co[x[9]]/(r*z*z))!=0
 assert sum(s.cancel(s.sympify(a['b0']).subs(p,0))==0 for a in good)==2
 for a in good:
  assert UnitLinear(K,[p,p-1]).isunit(K.from_sympy(s.sympify(a['b0'])))
 # All four exceptional signed A/B representatives are in this one orbit.
 match=[]
 for row in asp:
  assert s.simplify(s.sympify(row['g_prime'])-s.Rational(1,8))!=0
  if 'coefficients' not in row:continue
  co={s.Symbol(k):s.sympify(v) for k,v in row['coefficients'].items()}
  for eta in [1,-1]:
   target={**special,**{x[j]:eta*special[x[j]] for j in [8,10,11,15,16]}}
   if row['lambda_prime']=='2' and all(s.simplify(co[k]-v)==0 for k,v in target.items() if k not in [lam,g]):match.append((row['permutation'],eta))
 assert match==[((0,1,2,3),1),((2,3,0,1),-1)]
 # Two transformed rows at lambda1/2 match both signs of branch A.
 acount=0
 for row in asp:
  if row['lambda_prime']!='1/2' or 'coefficients' not in row:continue
  co={s.Symbol(k):s.sympify(v) for k,v in row['coefficients'].items()};av={s.Symbol(k):s.sympify(v) for k,v in cover['branches']['A']['normal'].items()}
  for eta in [1,-1]:
   target={**av,**{x[j]:eta*av[x[j]] for j in [8,10,11,15,16]}}
   if all(s.simplify(co[k]-v)==0 for k,v in target.items() if k not in [lam,g]):acount+=1
 assert acount==2;print('ALL ORBITS PASS',flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'x0=x1=1,x3=x4=x5=0,p=x2!=1, and full monomial orbit','zero_family':{str(k):str(v) for k,v in zero.items()},'special':{str(k):str(v) for k,v in special.items()},'regularity_zero':reg,'regularity_special':regs,'coverage':cover,'zero_actions':az,'special_actions':asp,'isomorphisms':'M_p^epsilon: p fixed and epsilon fixed, epsilon=0,1. Exceptional A/B signs form one further class N.','automorphisms':'M^0: identity Gm^2, 4 components p!=0,2 at p0; M^1: identity Gm,8 components p!=0,4 at p0. N: connected Gm^2.','overlap':'M_0^0=K and M_0^1=G^1 from first shared chart; no other previous-chart overlap.','limitations':['p=1,x5=0 and other shared charts, CI(2,3),CI(2,4), global classification, independent audit and novelty remain incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_zero_fifth_open_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: zero-fifth open chart, all regularity, coverage and ordinary orbits')
if __name__=='__main__':main()
