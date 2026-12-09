"""Complete the scalar-quarter,c0,planarcurvilinear4 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"planar_curvilinear4");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

def sym(co):return co.as_expr()if hasattr(co,'as_expr')else s.sympify(co)
def fmt(co):
    if hasattr(co,'ring'):return str(co).replace('**','^')
    terms=[]
    for mon,coefficient in s.Poly(sym(co),*sv,h,domain=s.QQ).terms():
        word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e)
        terms.append(str(coefficient)+('*'+word if word else''))
    return '+'.join(terms).replace('+-','-')or'0'
def verify_chart(name,substitutions,targets=(),unit=False):
    su={j:base.from_expr(s.sympify(co))for j,co in substitutions.items()}
    def sub(pol):
        for j,co in su.items():pol=pol.compose(v[j],co)
        return pol
    equations={}
    for pol in D['generators']:
        pp=sub(pol)
        if pp:pp=pp.monic();equations[tuple(pp.terms())]=pp
    pf=sub(D['pfaffian']);variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];su_sym={sv[j]:sym(co)for j,co in substitutions.items()}
    actual_targets=[s.expand(sym(co).subs(su_sym,simultaneous=True))for co in targets];actual_targets=[co for co in actual_targets if co!=0]
    script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);\n'
    if unit:script+='if(size(G)!=1){ERROR("Unit basis expected");}if(G[1]!=1){ERROR("Unit polynomial expected");}\n'
    else:
        assert actual_targets
        script+='if(size(G)<=1){ERROR("Nonunit control expected");}if(reduce(poly(1),G)!=1){ERROR("Negative membership control failed");}\nideal T='+','.join(fmt(co)for co in actual_targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target not zero");}}\n'
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("PLANAR_CURV4_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='planar_curvilinear4_elimination',marker='PLANAR_CURV4_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[1,0]=B;P[2,0]=Cc;P[3,0]=Dd;P[2,1]=B/2;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
def cubic_bound(values,field):
 CC=C.subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);CD=DomainMatrix.from_Matrix(CC).convert_to(field);SS=CD.extract(list(range(6)),list(range(6)));assert SS.det()!=0
 assert(CD.extract(list(range(6,12)),list(range(6,12)))-CD.extract(list(range(6,12)),list(range(6)))*SS.inv()*CD.extract(list(range(6)),list(range(6,12)))).is_zero_matrix
 RR=(DomainMatrix.from_Matrix(Z).convert_to(field)*CD.extract(list(range(12)),list(range(6)))).to_list();matrix=[]
 for side in(0,1):
  for j in range(6):
   for aa in range(4):
    row=[field.zero]*64
    for bb,cc in product(range(4),repeat=2):
     co=RR[4*bb+cc][j]
     if co:
      word=(aa,bb,cc)if side==0 else(bb,cc,aa);row[16*word[0]+4*word[1]+word[2]]=co
    matrix.append(row)
 DM=DomainMatrix(matrix,(48,64),field);ech,piv=DM.rref();assert len(piv)==42;BB=ech.extract(list(range(42)),list(range(64)));AA=DM.extract(list(range(48)),list(piv));assert(DM-AA*BB).is_zero_matrix

def elem(param,su):return new.subs({pp:0 for pp in(B,Cc,Dd,F,H)if pp!=param}).subs(su).applyfunc(s.expand)
assert new[0]==sv[0]and new[1]==sv[1]+B*sv[0]
assert elem(Cc,{sv[0]:1,sv[1]:0})[2]==sv[2]+Cc
assert elem(F,{sv[0]:1,sv[1]:0})[8]==sv[8]+2*F
assert elem(Dd,{sv[0]:1})[3]==sv[3]+Dd
assert elem(H,{sv[1]:0,sv[2]:0,sv[4]:1})[9]==sv[9]-2*H
assert elem(H,{sv[1]:0,sv[11]:1})[12]==sv[12]+H
for name,su in{
 'v0v4one':{0:1,4:1,1:0,2:0,3:0,8:0,9:0},
 'v0v11one':{0:1,11:1,4:0,1:0,2:0,3:0,8:0,12:0},
 'v0only':{0:1,4:0,11:0,1:0,2:0,3:0,8:0},
 'v0zero_v1one':{0:0,1:1,2:0,5:0,3:0,8:0,14:0}}.items():verify_chart(name,su,unit=True)
second={sv[0]:0,sv[1]:1};assert elem(B,second)[2]==sv[2]+B/2;assert elem(Cc,second)[5]==sv[5]+Cc;assert elem(F,second)[3]==sv[3]+F;assert elem(H,second)[8]==sv[8]+H;assert elem(Dd,second)[14]==sv[14]-Dd
for inds in([0],[1],[0,4],[0,11],[4,15],[8],[8,3,6]):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)
verify_chart('v0v1zero',{0:0,1:0},[sv[11],(sv[2]-2*sv[4])**2])
# v4nonzero:normalizev4=1 andkillv5/v6,then prove the compatibility needed to killv3/v13 together.
high={0:0,1:0,11:0,4:1,2:2,5:0,6:0};verify_chart('v4one_base',high,[sv[3]+2*sv[13]])
su={sv[0]:0,sv[1]:0,sv[11]:0,sv[4]:1,sv[2]:2};assert elem(B,su)[5]==sv[5]+B;assert elem(Cc,su)[6]==sv[6]+3*Cc;assert elem(H,su)[13]==sv[13]-H;assert elem(F,su)[14]==sv[14]-4*F;assert elem(Dd,su)[7]==sv[7]+Dd
highnormal={**high,13:0,3:0,7:0,14:0};verify_chart('v4one_normal',highnormal,[sv[j]for j in(8,9,10,12,16,17)]+[2*sv[15]*h+1])
cubic_bound({2:2,4:1,15:1},s.QQ_I)
# v4zero implies v2zero,while rhozero gives the exponential two-generator square quotient.
rho=-sv[12]+sv[8]/2;assert C[6,:6]==s.Matrix([[0,0,0,sv[0],sv[1]-sv[11],rho]])
last={0:0,1:0,2:0,4:0,11:0,12:sv[8]/2-1};x=sv[8];q=x*x-4*x+2;verify_chart('zero_rhoone',last,[sv[5],q]);assert s.expand(D['pfaffian'].as_expr().subs({sv[j]:0 for j in(0,1,2,4,5)})-sv[3]*sv[6]*sv[8])==0
su={sv[0]:0,sv[1]:0,sv[2]:0,sv[4]:0,sv[5]:0,sv[11]:0,sv[3]:1,sv[6]:1};assert elem(B,su)[9]==sv[9]+B*sv[8]/2;assert elem(Cc,su)[14]==sv[14]-Cc*sv[8];assert elem(H,su)[7]==sv[7]+H;assert elem(F,su)[10]==sv[10]+F*sv[8];assert elem(Dd,su)[15]==sv[15]-Dd*sv[8]
final={**last,5:0,3:1,6:1,9:0,10:0,14:0,15:0,7:0};verify_chart('zero_final',final,[sv[13],sv[16],x+2*h-4,q])
beta=s.Symbol('beta');root=2+s.sqrt(2);values={3:1,6:1,8:root,12:root/2-1,17:beta};cubic_bound(values,s.QQ.algebraic_field(s.I,s.sqrt(2)).frac_field(beta));assert s.Poly(q,x,domain=s.QQ_I).is_irreducible
result={'status':'PASS','scope':'Every scalar +/-iI,c0 algebra with planar curvilinear length4 base excluded.','primitive_kernel_dimension':18,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'cubic_obstructions':['Canonicalpoint v2=2,v4=v15=1,otherzero hasA3=22.','Both roots x=2+/-sqrt2 and allbeta have functionfieldrank42,soA3>=22.'],'limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.','Other degeneratefinite,empty,andpositivebase geometries,independent audit,novelty search,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_planar_curvilinear4_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: every scalar-quarter planar curvilinear length4 projection excluded')
