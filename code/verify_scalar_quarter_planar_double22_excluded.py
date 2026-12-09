"""Complete the scalar-quarter,c0,planardouble22 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"planar_double22");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("PLANAR_DOUBLE22_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='planar_double22_elimination',marker='PLANAR_DOUBLE22_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[3,0]=Dd;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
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

rho=-sv[12]+sv[8]/2;sigma=sv[14]/2-sv[16]
assert C[6,:6]==s.Matrix([[0,0,0,-sv[4],sv[1]-sv[11],rho]])and C[9,:6]==s.Matrix([[0,0,-sv[11],sv[6],0,sigma]])
targets=[sv[11]**2,sv[1]**2,sv[0]*sv[4],sv[0]*rho,sv[2]*sv[6],sv[2]*sigma,sv[4]*sv[6],sv[4]**2*sigma,sv[6]**2*rho];verify_chart('global_growth_targets',{},targets)
# If any ofv0/v2/v4/v6 is nonzero,the displayed KSrows yield an exponential square quotient.
assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(8,14,3,5)]).rank()==4
last={0:0,1:0,2:0,4:0,6:0,11:0,12:sv[8]/2-1,16:sv[14]/2-1,3:1,5:1,7:0};t,x,y,z=sv[8],sv[9],sv[13],sv[14];den=z*z-4*z+2;E=3*z*z-6*z+2
assert s.expand(D['pfaffian'].as_expr().subs({sv[j]:0 for j in(0,1,2,4,6)})+sv[3]*sv[5]*sv[9])==0
assert new[7].subs({sv[0]:0,sv[1]:0,sv[2]:0,sv[4]:0,sv[6]:0,sv[5]:1})==sv[7]+F
verify_chart('last_normal',last,[x*h+1,den*y-z,den*x-2*z*(z-1),(z-2)*t-2*(z-1)])
# All denominator nonvanishing follows before division:den=0 impliesz=0 then2=0;
# z=2 contradicts the last relation;z=0or1 contradictsxnonzero;then tnonzero.
su={sv[0]:0,sv[1]:0,sv[2]:0,sv[4]:0,sv[6]:0,sv[11]:0,sv[3]:1,sv[5]:1,sv[7]:0};remaining=new.subs({F:0,B:0,Cc:0}).subs(su).applyfunc(s.expand);assert all(s.expand(remaining[j]-co)==0 for j,co in {10:sv[10]+H*(1+x),15:sv[15]-Dd*t+H*z,17:sv[17]+Dd*(1-x)}.items())
beta,zz=s.symbols('beta z');dd=zz*zz-4*zz+2;xx=2*zz*(zz-1)/dd;yy=zz/dd;tt=2*(zz-1)/(zz-2);vals={3:1,5:1,9:xx,8:tt,13:yy,14:zz,12:tt/2-1,16:zz/2-1,17:beta};assert s.cancel(xx+1-(3*zz*zz-6*zz+2)/dd)==0;cubic_bound(vals,s.QQ_I.frac_field(zz,beta))
pol=s.Poly(3*zz*zz-6*zz+2,zz,domain=s.QQ_I);assert pol.is_irreducible
for p in(zz,zz-1,zz-2,dd):assert s.gcd(pol,s.Poly(p,zz,domain=s.QQ_I)).degree()==0
root=1+s.sqrt(3)/3;dd=root*root-4*root+2;tt=2*(root-1)/(root-2);vals={3:1,5:1,9:-1,8:tt,13:root/dd,14:root,12:tt/2-1,16:root/2-1,10:beta};cubic_bound(vals,s.QQ.algebraic_field(s.I,s.sqrt(3)).frac_field(beta))
result={'status':'PASS','scope':'Every scalar +/-iI,c0 algebra with planar two-double-point base excluded.','primitive_kernel_dimension':18,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'all_fiber_obstructions':[{'domain':'z*(z-1)*(z-2)*(z²-4z+2)*(3z²-6z+2)!=0,beta arbitrary','field':'QQ(i)(z,beta)','exact_rank':42,'uniform_degree3_dimension_lower_bound':22},{'domain':'Both roots of3z²-6z+2,beta arbitrary','field':'QQ(i,sqrt3)(beta)','exact_rank':42,'uniform_degree3_dimension_lower_bound':22}],'limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.','Other planarfinite,empty,andpositivebase geometries,independent audit,novelty search,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_planar_double22_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: every scalar-quarter planar two-double-point projection excluded')
