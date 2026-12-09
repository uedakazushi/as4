import sys,json,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import QuadraticFunctionField
r,t,T=s.symbols('r s T');K=s.QQ_I.frac_field(r,t);F=QuadraticFunctionField(s.Poly(T*T-(r*r-t*t+1),T,domain=K));one=F.one;zero=F.zero
cf=lambda p:F.from_sympy(s.sympify(p));AA=cf(-8*t*t*(r-t-1)**2/((r-t)*(t+1)));uu=cf((T+r-t-1)/(4*t*(r-t)*(r-t-1)));zz=cf(((r+1)*T-r*r-r*t+2*r+2*t*t+t-1)/(8*t*(r-t-1)));h13=-one/4-cf((r-t)/2)*uu;h3=cf(r/(t+1))*(one+2*h13+2*zz);h10=-(cf(r-2*t+3)+cf(4*(r+1))*h13+cf(4*(r-2*t+1))*zz)/cf(4*(r+1));vals={0:one,1:cf(r),6:cf(t),2:uu,3:h3,4:2*zz+one,5:zz,7:-uu,8:2*h10,9:h10+h13+zz+one/4,10:h10,13:h13};oddset={2,3,4,5,7,8,9,10,13};D=build_model(True,'simple3_lambda3');v=D['symbols'];R=D['ring'];RC,*_=ring(list(v),s.QQ_I);loc=dict(zip(map(str,v),v));start=time.monotonic()
def ev(p,parity):
 ans=zero
 for mon,c in p.terms():
  o=sum(mon[j]for j in oddset);assert o%2==parity;term=cf(p.ring.domain.to_sympy(c))*AA**((o-parity)//2)
  for j,e in enumerate(mon):
   if e:term*=vals[j]**e
  ans+=term
 return ans
rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text())
for name,text in rec['high_solutions'].items():
 num,den=s.cancel(s.sympify(text,locals=loc)).as_numer_denom();vals[int(name[1:])]=ev(R.from_expr(num),0)/ev(R.from_expr(den),0)
print('HIGH_DERIVED',round(time.monotonic()-start,2),flush=True);X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];C=[]
for j,row in enumerate(D['matrix'].tolist()):C.append([ev(R.from_expr(p),int((j in X)!=(k in X)))for k,p in enumerate(row)])
AM=D['matrix'].extract(X,X).subs({v[0]:1,v[1]:r,v[6]:t});AI=DM.from_Matrix(AM).convert_to(K).inv().to_Matrix();AI=[[cf(p)for p in row]for row in AI.tolist()]
for j in range(6):
 for k in range(6):assert C[Y[j]][Y[k]]==AA*sum((C[Y[j]][X[a]]*AI[a][b]*C[X[b]][Y[k]]for a in range(6)for b in range(6)),zero)
print('ALL_SCHUR_IDENTITIES_PASS',round(time.monotonic()-start,2),flush=True)
for name,parity in(('odd_quadratics',1),('even_quadratics',0)):
 for p in json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+name+'.json').read_text())['quadratic_polynomials']:assert ev(R.from_expr(s.sympify(p,locals=loc)),parity)==zero
P=ev(D['pfaffian'],1);assert P;PC=F.to_sympy(P);pp=P.rep.to_list();pa=pp[-1]if pp else K.zero;pb=pp[-2]if len(pp)>1 else K.zero;norm=pa*pa-K.from_sympy(r*r-t*t+1)*pb*pb;print('PFAFFIAN_OVER_a',s.factor(PC),'NORM',s.factor(K.to_sympy(norm)),flush=True)
Wold=D['frame']*D['matrix']*D['frame'].T;W=[]
for row in range(16):
 out=[]
 for col in range(16):
  count=sum(q==3 for q in(row//4,row%4,col//4,col%4));out.append(ev(RC.from_expr(s.expand(Wold[row,col])),count%2)/AA**(count//2))
 W.append(out)
wf=[co for row in W for co in row]
for j in range(256):
 word=[j//64,(j//16)%4,(j//4)%4,j%4];left=word[1:]+word[:1];k=sum(a*4**(3-i)for i,a in enumerate(left));assert wf[j]+cf(s.I)*wf[k]==zero
Rold=D['frame']*D['matrix'][:,:6];RR=[]
for row in range(16):
 out=[]
 for col in range(6):
  count=int(row//4==3)+int(row%4==3);colpar=int(col>=3);p=(count+colpar)%2;out.append(ev(RC.from_expr(s.expand(Rold[row,col])),p)*AA**((p-count-colpar)//2))
 RR.append(out)
report={'scope':'ConditionalAaxis/flag010genericcandidatefamilyonly;coverageandregularitynotyetproved.','low_cover':'T^2=r^2-s^2+1','a_squared':str(s.factor(F.to_sympy(AA))),'odd_over_a':{str(j):str(s.factor(F.to_sympy(vals[j])))for j in sorted(oddset)},'high_coordinates':{str(j):str(s.factor(F.to_sympy(vals[j])))for j in(11,12,14)},'PfSS_over_a':str(s.factor(PC)),'PfSS_over_a_norm':str(s.factor(K.to_sympy(norm))),'all_Schur_and_five_Q_verified':True,'all256cyclic_verified':True,'W_after_d_over_a':[[str(F.to_sympy(co))for co in row]for row in W],'R_after_d_over_a':[[str(F.to_sympy(co))for co in row]for row in RR]};Path('work/1321_lambda3_conditional_family_model_report.json').write_text(json.dumps(report,indent=2)+'\n');print('CONDITIONAL_FAMILY_FULL_SCHUR_QQ_COVER_PASS',round(time.monotonic()-start,2),flush=True)
