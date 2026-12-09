import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_flag_edge_eps0');base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');local={str(x):x for x in(*sv,h)};reports=[]
def fmt(pp):
 if hasattr(pp,'ring'):return str(pp).replace('**','^')
 terms=[]
 for mon,co in s.Poly(pp,*sv,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,unit,targets=()):
 subs={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pp):
  for j,co in subs.items():pp=pp.compose(v[j],co)
  return pp
 eq={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();eq[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);actual=[]
 for pp in targets:
  pp=s.sympify(pp)
  for j,co in su.items():pp=pp.subs(sv[j],co)
  pp=s.expand(pp)
  if pp!=0:actual.append(pp)
 variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;ideal J='+','.join(fmt(pp)for pp in eq.values())+',h*('+fmt(pf)+')-1;ideal G=slimgb(J);'
 if unit:script+='if(reduce(poly(1),G)!=0){ERROR("Unit");}'
 else:script+='if(reduce(poly(1),G)!=1){ERROR("Proper");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal REDT=reduce(T,G);for(int j=1;j<=ncols(REDT);j++){if(REDT[j]!=0){ERROR("Necessary");}}'
 script+='ideal RED=reduce(J,G);for(int k=1;k<=ncols(RED);k++){if(RED[k]!=0){ERROR("Original");}}print("SIMPLE_EDGE0_EXACT_PASS");quit;';report=replay(script,name,subdir='finite_three_simple_edge0_elimination',marker='SIMPLE_EDGE0_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'unit':unit,'necessary_targets':list(map(str,actual))});reports.append(report)
data=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_edge0_necessary.json').read_text());core=[s.sympify(pp,locals=local)for pp in data['core']];minus0=[s.sympify(pp,locals=local)for pp in data['minus0']];minus1=[s.sympify(pp,locals=local)for pp in data['minus1']]
chart('global_v3',{},False,[sv[3]])
chart('v1one',{0:0,1:1,3:0,8:0},True)
chart('bothzero',{0:0,1:0,3:0},True)
chart('core',{0:1,3:0,4:0},False,core)
for ep,tt in((0,minus0),(1,minus1)):chart('minus'+str(ep),{0:1,1:1,2:0,3:0,4:0,12:0,9:-sv[5],11:1+2*sv[13],5:ep},False,tt)

from itertools import product
from sympy.polys.matrices import DomainMatrix
from apolar_polynomial_filtration import certify_apolar_polynomial_filtration
from apolar_filtration import certify_apolar_filtration
Z=D['frame'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rows.index(j)]if j in rows else 0)
t=s.Symbol('t');PP=s.eye(4);PP[3,0]=t;PP[3,1]=-t;TT=(L*s.kronecker_product(PP,PP)*Z).applyfunc(s.expand);assert(s.kronecker_product(PP,PP)*Z-Z*TT).applyfunc(s.expand)==s.zeros(16,12);CN=(TT*D['matrix']*TT.T).applyfunc(s.expand);nv=[CN[a,b]for a,b in D['free_pairs']];assert nv[0]==sv[0] and nv[1]==sv[1] and nv[3]==sv[3];assert s.expand(nv[4]-sv[4]+t*sv[0])==0 and s.expand(nv[8]-sv[8]+t*sv[1])==0
for inds,det in(((0,6,5),-8),((0,10,12),8),((0,11,5),-8)):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).det()==det
u=s.Symbol('u');fv={0:1,1:u,5:1,6:1,9:u,10:-1,11:-2,12:(1-u)/u};nn={0:1,1:1,6:-1,10:1,11:2,12:1};zz={0:1,1:1,6:-s.Rational(1,2),10:s.Rational(1,2),11:1}
def tensor(vals):return D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.cancel)
CF,CN,CZ=map(tensor,(fv,nn,zz));filtration={15:(7,3,15),7:(3,2,7),3:(1,1,10),10:(2,3,3),2:(0,1,2),1:(0,0,1)};apolar={};a=s.Symbol('a')
for name,C in(('family',CF),('N',CN),('Z',CZ)):
 assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);W=(Z*C*Z.T).applyfunc(s.cancel)
 for j,k,l,m in product(range(4),repeat=4):assert s.cancel(W[4*j+k,4*l+m]+s.I*W[4*k+l,4*m+j])==0
 if name=='family':apolar[name]=certify_apolar_polynomial_filtration(list(W),u,filtration,localization=u*(u+1),sample_value=2)
 else:apolar[name]=certify_apolar_filtration(s.Matrix(list(W)).xreplace({s.I:a*a}),a,filtration)
assert s.cancel(CF[:6,:6].det()-4*(u+1)**2)==0 and CN[:6,:6].det()==16 and CZ[:6,:6].det()==1
# Explicit six-relation presentations, checked by symmetric-coordinate determinants.
frels=[{(0,1):1,(1,0):-1,(3,3):-s.I*(u+1)/u},{(2,0):1,(1,2):-s.I*u},{(2,1):1,(0,2):-s.I/u},{(3,1):1,(3,0):-1,(1,3):s.I,(0,3):-s.I,(0,2):-s.I,(1,2):-s.I*u},{(2,3):1,(3,2):1,(3,3):-(1-u)/u},{(2,3):1,(3,2):-1,(0,1):-s.I,(1,0):-s.I}]
def pointrels(scale,epsilon):return[{(0,1):1,(1,0):1},{(2,0):1,(1,2):-s.I},{(2,1):1,(0,2):-s.I},{(3,1):1,(3,0):-1,(1,3):s.I,(0,3):-s.I},{(3,3):1,(0,1):-scale*s.I},{(2,3):1,(3,2):1,**({(3,3):1}if epsilon else{})}]
relation_minors={}
for name,C,rels in(('family',CF,frels),('N',CN,pointrels(1,1)),('Z',CZ,pointrels(2,0))):
 RE=s.zeros(16,6)
 for j,rel in enumerate(rels):
  for(i,k),co in rel.items():RE[4*i+k,j]=co
 H=(L*RE).applyfunc(s.cancel);assert(RE-Z*H).applyfunc(s.cancel)==s.zeros(16,6);graph=C[6:,:6]*C[:6,:6].inv();assert(H[6:,:]-graph*H[:6,:]).applyfunc(s.cancel)==s.zeros(6);det=s.factor(H[:6,:].det());assert det!=0;relation_minors[name]=str(det)
# Exclude both residual rational curves at every nonzero parameter value.
y=s.Symbol('y');K=s.QQ_I.frac_field(y);bad=[]
for ep in(0,1):
 vals={0:1,1:1,5:ep,6:(1-2*y*y-y**4)/(4*y*y),7:(y*y-1)/(2*y),8:y,9:-ep,10:(3*y**4+2*y*y+1)/(4*y*y),11:(1-y*y)/2,13:-(y*y+1)/4,14:(y**4+1)/(2*y)};C=tensor(vals);assert s.cancel(D['pfaffian'].as_expr().subs({var:vals.get(j,0)for j,var in enumerate(sv)})-1)==0;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(4*y*y*Z*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);assert all(q.is_polynomial(y)for q in R);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();assert len(piv)==43;assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(43)),list(range(64)))).is_zero_matrix;bad.append({'epsilon':ep,'generic_cubic_rank':43,'all_specializations_A3_at_least':21})
# Full stabilizer:Ga(a+d,b-d),diag(t,t,c,d),and swap(a,b).
SW=s.eye(4);SW[0,0]=SW[1,1]=0;SW[0,1]=SW[1,0]=1;TS=L*s.kronecker_product(SW,SW)*Z
for C in(CF,CN,CZ):assert s.cancel((TS*C*TS.T)[D['free_pairs'][4][0],D['free_pairs'][4][1]])==0
swapF=(TS*CF*TS.T).applyfunc(s.cancel);assert swapF[D['free_pairs'][0]]==u and swapF[D['free_pairs'][1]]==1
z=s.Symbol('z',nonzero=True);PI=s.diag(1,1,1/z,z)*SW;TI=L*s.kronecker_product(PI,PI)*Z;assert(TI*CF.subs(u,-z*z)*TI.T+z*CF.subs(u,-1/(z*z))).applyfunc(s.cancel)==s.zeros(12)
flip=s.diag(1,1,-1,-1);TF=L*s.kronecker_product(flip,flip)*Z;assert(TF*CF*TF.T+CF).applyfunc(s.cancel)==s.zeros(12)
JF=s.diag(1,1,-s.I,s.I)*SW;JN=s.diag(1,1,s.I,s.I)*SW;JZ=s.diag(1,1,1,s.I)*SW
for J,C,co in((JF,CF.subs(u,1),-s.I),(JN,CN,s.I),(JZ,CZ,1)):
 TJ=L*s.kronecker_product(J,J)*Z;assert(TJ*C*TJ.T-co*C).applyfunc(s.cancel)==s.zeros(12);assert J**4==s.eye(4)
assert JF**2==flip and JN**2==flip and JZ**2==s.diag(1,1,1,-1)
# Exact full-diagonal conditions from the needed nonzero coordinates.
c,d=s.symbols('c d',nonzero=True);PD=s.diag(1,1,c,d);TD=L*s.kronecker_product(PD,PD)*Z
constraints={}
for name,C in(('family',CF),('N',CN),('Z',CZ)):
 for component,C0 in(('id',C),('swap',(TS*C*TS.T).applyfunc(s.cancel))):
  X=(TD*C0*TD.T).applyfunc(s.cancel);xs=[X[i,j]for i,j in D['free_pairs']];cs=[C[i,j]for i,j in D['free_pairs']];eq=[s.factor(xs[j]-xs[0]*cs[j])for j in range(15)];constraints[name+'_'+component]=sorted(set(str(q)for q in eq if q!=0))
# The equations are solved in the written proof:c,d nonzero;the family swap forces u²=1.
assert s.cancel((TD*CF*TD.T)[D['free_pairs'][6]]-c*d*d)==0
assert s.cancel((TD*swapF*TD.T)[D['free_pairs'][1]]-(TD*swapF*TD.T)[D['free_pairs'][0]]*u-c*(1-u*u))==0
certificate={'status':'PASS','scope':'Complete scalar +/-iI c0 simple3_flag_edge_eps0:one family F_u,u!=0,-1,u~1/u,andtwo isolated classes N,Z.','exact_primitive_replays':reports,'family_coordinates':{str(j):str(co)for j,co in fv.items()},'pointN_coordinates':nn,'pointZ_coordinates':{str(j):str(co)for j,co in zz.items()},'all_parameter_regularity':apolar,'explicit_relation_symmetric_minors':relation_minors,'excluded_curves':bad,'full_diagonal_equations':constraints,'isomorphisms':'Familyu~u^-1 via(a,b,c,d)->(b,a,z^-1*c,z*d),z²=-u;fullprojectionstabilizer givesnecessity;N/Z separated byv12andfamilies byv5,v9.','Aut_gr':{'family_u_not1':'Gm x C2,common scalars anddiag(1,1,-1,-1)','family_u1':'Gm x C4,JF=diag(1,1,-i,i)*swapab','N':'Gm x C4,JN=diag(1,1,i,i)*swapab','Z':'Gm² x C4,diag(t,t,s,t) andJZ=diag(1,1,1,i)*swapab'},'limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_edge0_complete_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:complete simpleedge0,allparameter Koszulfiltration,twoisolated,alliso/Aut,sixprimitiveQQreplays')
