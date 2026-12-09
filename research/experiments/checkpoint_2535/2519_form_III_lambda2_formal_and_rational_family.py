"""Exact finite Schur lift; rational guesses are accepted only by original rank identities."""
import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from sympy.series.approximants import approximants
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);L=s.Symbol('L');params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:L+2,u:0,w:0})for c in row]for row in r['polynomial_kernel']]);K=s.QQ;zero=K.zero;order=18;free=[j for j in range(12)if j!=10];v0=DM.from_Matrix(s.Matrix([s.Rational(13,8),-s.Rational(7,4),-1,s.Rational(1,2),-s.Rational(9,8),0,s.Rational(25,8),s.Rational(1,2),-s.Rational(9,4),s.Rational(5,2),1,0])).convert_to(K);maxd=max(s.degree(c,L)for c in N if c);NC={j:DM.from_Matrix(N.applyfunc(lambda q:s.Poly(q,L).nth(j))).convert_to(K)for j in range(maxd+1)}
def alt(vector):
 out=[[zero]*12 for _ in range(12)]
 for co,(i,j)in zip(vector,PAIRS):out[i][j]=co;out[j][i]=-co
 return DM(out,(12,12),K)
def altV(vc):return alt([r[0]for r in vc.to_list()])
C0=altV(NC[0]*v0);A0=C0.extract(range(6),range(6));B0=C0.extract(range(6),range(6,12));U=(-A0.inv()*B0).vstack(DM.eye(6,K));assert(C0*U).is_zero_matrix;forms=[]
for j in free:
 S=U.transpose()*alt([row[j]for row in NC[0].to_list()])*U;raw=S.to_list();forms.append([raw[i][j]for i,j in itertools.combinations(range(6),2)])
relative=DM([list(row)for row in zip(*forms)],(15,11),K);_,piv=relative.transpose().rref();assert len(piv)==11;LI=relative.extract(piv,range(11)).inv();vcoef={0:v0};Acoef={0:A0};Bcoef={0:DM.zeros((6,6),K)};Hcoef={0:A0.inv()};records=[]
for degree in range(1,order+1):
 for j in range(degree-1):
  if j in Hcoef:continue
  total=DM.zeros((6,6),K)
  for a in range(1,j+1):total=total+Acoef[a]*Hcoef[j-a]
  Hcoef[j]=-Hcoef[0]*total
 CV=DM.zeros((66,1),K)
 for a,NN in NC.items():
  if degree-a in vcoef:CV=CV+NN*vcoef[degree-a]
 CM=altV(CV);S=U.transpose()*CM*U
 for a in range(1,degree):
  for c in range(1,degree-a+1):
   b=degree-a-c
   if b in Hcoef and a in Bcoef and c in Bcoef:S=S+Bcoef[a].transpose()*Hcoef[b]*Bcoef[c]
 raw=S.to_list();rhs=DM([[raw[i][j]]for i,j in itertools.combinations(range(6),2)],(15,1),K);small=-LI*rhs.extract(piv,[0]);residual=relative*small+rhs
 if not residual.is_zero_matrix:
  report={'status':'EXACT_FIRST_ORDER_OBSTRUCTION_AT_LAMBDA2'if degree==1 else'EXACT_FINITE_FORMAL_OBSTRUCTION','scope':'Original Schur system at lambda2 original candidate under parameter direction Qbc+aa+Lac; no firstorderformalcontinuation inthisdirection. NOT a nonexistence theorem for otherL/fibers/generalQ.','order':degree,'relative_Jacobian_rank':11,'full_Jacobian_rank':relative.hstack(rhs).rank(),'unresolved_original_fifteen_residuals':[str(K.to_sympy(r[0]))for r in residual.to_list()],'seconds':time.monotonic()-start};Path('work/2519_form_III_lambda2_formal_and_rational_family.json').write_text(json.dumps(report,indent=2)+'\n');print('EXACT_FORM_III_FORMAL_OBSTRUCTION',report,flush=True);raise SystemExit(0)
 vc=[[zero]for _ in range(12)]
 for j,co in zip(free,small.to_list()):vc[j]=co
 vc=DM(vc,(12,1),K);vcoef[degree]=vc;full=CM+altV(NC[0]*vc);Acoef[degree]=full.extract(range(6),range(6));Bcoef[degree]=full.extract(range(6),range(12))*U;records.append({'order':degree,'all15_residuals_zero':True});print('FORM_III_EXACT_FORMAL_LIFT_ORDER',degree,'SECONDS',time.monotonic()-start,flush=True)
functions=[]
for j in range(12):
 coefficients=[K.to_sympy(vcoef[n].to_list()[j][0])for n in range(order+1)];guesses=list(approximants(coefficients,L));guess=s.cancel(guesses[-1])if guesses else s.Integer(0);num,den=guess.as_numer_denom();assert s.degree(num,L)<=8 and s.degree(den,L)<=8,(j,guess)
 assert s.series(guess,L,0,order+1).removeO()==sum(co*L**n for n,co in enumerate(coefficients));functions.append(guess)
print('FORM_III_RATIONAL_PROPOSAL',list(map(str,functions)),flush=True)
field=s.QQ.frac_field(L);CC=DM.from_Matrix(altV(NC[0]*v0).to_Matrix()).convert_to(field)if False else None
C=s.zeros(12)
for co,(i,j)in zip(N*s.Matrix(functions),PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
CC=DM.from_Matrix(C).convert_to(field);AA=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*AA.inv();assert(CC-TG*AA*TG.transpose()).is_zero_matrix
@lru_cache(None)
def pf(ix):
 if not ix:return field.one
 if len(ix)==2:return CC.to_list()[ix[0]][ix[1]]
 return sum(((-1 if j%2==0 else 1)*CC.to_list()[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),field.zero)
P=pf(tuple(range(6)));assert P;report={'status':'PASS_EXACT_ORIGINAL_RATIONAL_RANK6_FAMILY','scope':'Actual rational formIII rank6 scalarcyclic family constructed fromIV; ambient necessity/ASregularity/allclosedclassification remain separate','parameter':'L=lambda-2','formal_orders':records,'v':list(map(str,functions)),'P':str(s.factor(P.as_expr())),'original_rank6_schur_identity':True,'seconds':time.monotonic()-start};Path('work/2519_form_III_lambda2_formal_and_rational_family.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_ACTUAL_FORM_III_RATIONAL_FAMILY_ORIGINAL_RANK6_P',report['P'],'SECONDS',time.monotonic()-start,flush=True)
