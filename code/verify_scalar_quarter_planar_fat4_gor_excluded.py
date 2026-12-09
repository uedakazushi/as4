"""Complete the scalar-quarter,c0,planarGorensteinfat4 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"planar_fat4_gor");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("PLANAR_FAT4_GOR_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='planar_fat4_gor_elimination',marker='PLANAR_FAT4_GOR_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[1,0]=B;P[2,0]=Cc;P[3,0]=Dd;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)

assert all(new[j]==sv[j]for j in(0,4,11))
def elem(param,su):return new.subs({pp:0 for pp in(B,Cc,Dd,F,H)if pp!=param}).subs(su).applyfunc(s.expand)
assert elem(B,{sv[0]:1})[1]==sv[1]+B
assert elem(Cc,{sv[0]:1})[2]==sv[2]+Cc
assert elem(Dd,{sv[0]:1})[3]==sv[3]+Dd
assert elem(F,{sv[0]:1})[8]==sv[8]-2*F
assert elem(H,{sv[4]:1})[9]==sv[9]-2*H
assert elem(H,{sv[11]:1})[12]==sv[12]+H
assert elem(F,{sv[11]:1})[13]==sv[13]-F
assert elem(Dd,{sv[11]:1})[16]==sv[16]+Dd
for inds in([0,4],[0,11],[0,9],[8,9],[8,9,1],[8,9,1,7]):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)
rho=-sv[12]+sv[8]/2;sigma=-sv[13]+sv[9]/2;assert C[6,:6]==s.Matrix([[0,0,0,-sv[0],-sv[11],rho]])and C[7,:6]==s.Matrix([[0,0,0,sv[11],-sv[4],sigma]])
for name,su in{
 'v0v4one':{0:1,4:1,1:0,2:0,3:0,8:0,9:0},
 'v0v11one':{0:1,11:1,4:0,1:0,2:0,3:0,8:0,12:0},
 'v0only':{0:1,4:0,11:0,1:0,2:0,3:0,8:0,13:sv[9]/2-1},
 'v11only':{0:0,4:0,11:1,12:0,13:0,16:0}}.items():verify_chart(name,su,unit=True)
# b,c interchange covers the unlisted v4-first flags and the final v6-first branch.
swap=s.eye(4);swap[1,1]=swap[2,2]=0;swap[1,2]=swap[2,1]=1;SP=(L*s.kronecker_product(swap,swap)*Z).applyfunc(s.expand);SC=SP*C*SP.T;sw=s.Matrix([s.expand(SC[a,b])for a,b in D['free_pairs']]);assert sw[0]==sv[4]and sw[4]==sv[0]and sw[11]==-sv[11]and sw[1]==sv[6]and sw[6]==sv[1]
last={0:0,4:0,11:0,12:sv[8]/2-1,13:sv[9]/2-1};x=sv[9];q=x*x-4*x+2;verify_chart('allzero',last,[sv[2],sv[5],sv[8]-x,q,sv[1]*sv[6],2*(sv[3]*sv[6]+sv[1]*sv[7])*h+x-4])
assert s.gcd(s.Poly(q,x),s.Poly(x*(x-4),x)).degree()==0
su={sv[0]:0,sv[4]:0,sv[11]:0,sv[1]:1,sv[6]:0,sv[2]:0,sv[5]:0,sv[8]:x,sv[9]:x};assert elem(F,su)[3]==sv[3]+F
assert elem(H,su)[10]==sv[10]+H*x
assert elem(B,su)[14]==sv[14]+B*x
assert elem(Dd,su)[15]==sv[15]-Dd*x
normalized={**last,1:1,6:0,2:0,5:0,3:0,10:0,14:0,15:0};verify_chart('allzero_v1one',normalized,[sv[7]-sv[16],sv[8]-x,q,2*sv[16]*h+x-4])
verify_chart('allzero_final',{**normalized,7:1},[sv[16]-1,sv[8]-x,q,x+2*h-4])
# The two algebraic branches and all beta fibers have uniformly excessive cubic growth.
beta=s.Symbol('beta');root=2+s.sqrt(2);values={1:1,7:1,16:1,8:root,9:root,12:root/2-1,13:root/2-1,17:beta};field=s.QQ.algebraic_field(s.I,s.sqrt(2)).frac_field(beta);CC=C.subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);CD=DomainMatrix.from_Matrix(CC).convert_to(field);SS=CD.extract(list(range(6)),list(range(6)));assert SS.det()!=0 and(CD.extract(list(range(6,12)),list(range(6,12)))-CD.extract(list(range(6,12)),list(range(6)))*SS.inv()*CD.extract(list(range(6)),list(range(6,12)))).is_zero_matrix;RR=(DomainMatrix.from_Matrix(Z).convert_to(field)*CD.extract(list(range(12)),list(range(6)))).to_list();matrix=[]
for side in(0,1):
 for j in range(6):
  for aa in range(4):
   row=[field.zero]*64
   for bb,cc in product(range(4),repeat=2):
    co=RR[4*bb+cc][j]
    if co:
     word=(aa,bb,cc)if side==0 else(bb,cc,aa);row[16*word[0]+4*word[1]+word[2]]=co
   matrix.append(row)
DM=DomainMatrix(matrix,(48,64),field);ech,piv=DM.rref();assert len(piv)==42;BB=ech.extract(list(range(42)),list(range(64)));AA=DM.extract(list(range(48)),list(piv));assert(DM-AA*BB).is_zero_matrix and s.Poly(q,x,domain=s.QQ_I).is_irreducible
result={'status':'PASS','scope':'Every scalar +/-iI,c0 algebra with planar embeddingdimension2 Gorenstein length4 base excluded.','primitive_kernel_dimension':18,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'all_fiber_cubic_obstruction':{'field':'QQ(i,sqrt2)(beta)','rank':42,'degree3_dimension_lower_bound':22,'other_branch':'Irreducibility ofx²-4x+2 overQQ(i) supplies the embedding fixing i.'},'limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.','Other degeneratefinite,empty,andpositivebase geometries,independent audit,novelty search,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_planar_fat4_gor_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: every scalar-quarter planar Gorenstein length4 projection excluded')
