"""Complete the scalar-quarter,c0,nondegenerate2+1+1 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from flint import fmpz_mat
from math import lcm
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
from verify_scalar_quarter_nonreduced_211_cubic_obstructions import verify_family
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True);base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("NONREDUCED_211_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name);result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

# Every normalization below uses independent characters. Algebraic closedness
# makes their torus morphism surjective; their determinants need not be +-1.
for inds in ([0],[0,1],[0,1,3],[0,1,3,10],[8,4],[8,7,4],[8,4,9]):
    assert s.Matrix.hstack(*[s.Matrix(weights[j])for j in inds]).rank()==len(inds)
assert all(weights[j]==weights[8]for j in (10,11,14))
# Exact Ga and simple-point exchange actions on the complete primitive kernel.
lam=s.Symbol('lam');P6=s.eye(6);P6[3,1]=lam;P6[4,2]=lam;P12=s.diag(P6,P6);CP=(P12*C*P12.T).applyfunc(s.expand);pairs=list(combinations(range(12),2));new=s.Matrix([CP[a,b]for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in pairs])).applyfunc(s.expand)==s.zeros(66,1)
assert new[0]==sv[0]and new[1]==sv[1]and new[2]==sv[2]+lam*sv[0]and new[3]==sv[3]+lam*sv[1]and new[16]==sv[16]+lam*sv[9]
rcoord=sv[8]/2-sv[10]+sv[11]/2-sv[14];assert s.expand(new[8]/2-new[10]+new[11]/2-new[14]-rcoord)==0
P4=s.eye(4);P4[1,0]=lam;assert(s.kronecker_product(P4,P4)*Z-Z*P12).applyfunc(s.expand)==s.zeros(16,12)
P4=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]]);Q=s.kronecker_product(P4,P4);rows=Z.T.rref()[1];LI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:LI[a,rows.index(b)]if b in rows else 0);P12=(L*Q*Z).applyfunc(s.expand);assert Q*Z==Z*P12;CP=P12*C*P12.T;sw=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert sw[0]==sv[1]and sw[1]==sv[0]and sw[9]==sv[13]and sw[13]==sv[9]and sw[4]==sv[4]and s.expand(sw[8]/2-sw[10]+sw[11]/2-sw[14]-rcoord)==0

verify_chart('one_nonzero',{0:1,1:0,2:0},unit=True)
verify_chart('both_v3zero',{0:1,1:1,2:0,3:0},unit=True)
points={
 'v10one':{0:1,1:1,3:1,7:2,8:2,9:-2,10:1,13:-2,15:2,16:-4,17:-2},
 'v10zero':{0:1,1:1,3:1,9:-2,11:2,12:2,13:-2,14:1,17:2}}
point=[s.sympify(points['v10one'].get(j,0))for j in range(18)];verify_chart('both_v10one',{0:1,1:1,2:0,3:1,10:1},[(sv[j]-point[j])**4 for j in range(18)])
z=sv[14];parampoint={0:1,1:1,3:1,9:-2*z*z,11:2*z,12:2*z,13:-2*z*z,14:z,17:2*z*z};verify_chart('both_v10zero',{0:1,1:1,2:0,3:1,10:0},[(sv[j]-parampoint.get(j,0))**4 for j in range(18)]+[(8*z**3*h-1)**4])

# The only points from these two charts fail the fifth Hilbert coefficient.
def verify_degree5_point(values):
    su={sv[j]:s.sympify(values.get(j,0))for j in range(18)};CC=C.subs(su);assert CC[:6,:6].det()!=0 and(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.cancel);rr=R.T.tolist();integer_rows=[]
    for pos in range(4):
        for left in product(range(4),repeat=pos):
            for right in product(range(4),repeat=3-pos):
                for rel in rr:
                    entries=[];den=1
                    for(a,b),co in zip(product(range(4),repeat=2),rel):
                        if co:
                            re,im=co.as_real_imag();re,im=s.Rational(re),s.Rational(im);den=lcm(den,int(re.q),int(im.q));index=0
                            for x in left+(a,b)+right:index=4*index+x
                            entries.append((index,re,im))
                    row=[0]*2048;other=[0]*2048
                    for k,re,im in entries:a,b=int(re*den),int(im*den);row[k]=a;row[1024+k]=-b;other[k]=b;other[1024+k]=a
                    integer_rows.extend((row,other))
    rank=fmpz_mat(integer_rows).rank();assert rank==1934
    return {'realified_integer_relation_rank':rank,'degree5_dimension':1024-rank//2,'required_dimension':56}
badpoints={name:verify_degree5_point(values)for name,values in points.items()};print('BAD_CANONICAL_POINTS_EXACT_DEGREE5_PASS',flush=True)

r1={0:0,1:0,8:2+2*sv[10]-sv[11]+2*sv[14]};qpoly=sv[6]*(sv[11]**2+4*sv[14]**2);f7=2*sv[7]**2*sv[12]-sv[7];f12=2*sv[7]*sv[12]**2-sv[12]
verify_chart('r1_base',r1,[qpoly,f7,f12]);shifted=qpoly.subs(dict(zip(sv,new)),simultaneous=True);assert s.expand(shifted.subs(lam,1)+shifted.subs(lam,-1)-2*qpoly-4*sv[6]**3)==0
verify_chart('r1_v7one_v4zero',{**r1,6:0,7:1,4:0},unit=True)
jpoint={4:1,7:1,8:1,11:1,12:s.Rational(1,2)};verify_chart('r1_J',{**r1,6:0,7:1,4:1},[(sv[j]-jpoint.get(j,0))**4 for j in range(18)])
remaining={**r1,6:0,7:0,12:0};verify_chart('r1_remaining',remaining,[sv[2],sv[3]])
normalized={**remaining,2:0,3:0,4:1}
expected={4:1,5:z,8:1,9:1,10:-z,11:1,13:sv[13],14:z,15:-2*z,17:sv[17]};verify_chart('r1_v9one',{**normalized,9:1,16:0},[(sv[j]-expected.get(j,0))**4 for j in range(18)]+[(4*z*z+1)**4,(h-1)**4])
x,y,z=sv[10],sv[11],sv[14];F=y*y+4*z*z;H=y*y+8*x*z-4*y*z-2*y+4*z*z+4*z;verify_chart('r1_pure',{**normalized,9:0,13:0},[H,2*sv[5]+2*x-y+1,F*(2+2*x-2*y+2*z),F*sv[16],F*sv[17]])
badfamilies=[verify_family(name)for name in('v9_plus','v9_minus','line_plus','line_minus')]

# Close the remaining affine conic by the explicit Ore parameter inverse.
p,r,yy,zz,u=s.symbols('p r y z u');dd=p*p+s.I
ore=[s.Integer(0)]*18
for j,co in{4:1,5:-s.I*(p*p-s.I)/(2*dd),8:(p-1)*(p-s.I)/dd,10:s.I*(p-1)*(p+s.I)/(2*dd),11:(p-1)*(p-s.I)/dd,14:-s.I*(p+1)*(p-s.I)/(2*dd),15:(s.I*(p-1)*(p+s.I)+(1-s.I)*r)/dd}.items():ore[j]=co
RO=s.zeros(16,6);qo=s.I/p;to=s.I*p*p;so=qo*(2*s.I-r/p)
for j,rel in enumerate([{(0,1):1,(1,0):-1,(1,1):-s.I},{(2,1):1,(1,2):-p},{(3,1):1,(1,3):-qo},{(2,0):1,(0,2):-p,(1,2):-r},{(3,0):1,(0,3):-qo,(1,3):-so},{(3,2):1,(2,3):-to}]):
    for(a,b),co in rel.items():RO[4*a+b,j]=co
CO=s.zeros(6)
for(a,b),co in{(0,5):1,(1,2):s.I*p-r,(1,4):-p,(2,3):-p}.items():CO[a,b]=co;CO[b,a]=-co
assert(Z*C.subs(dict(zip(sv,ore)))*Z.T+RO*CO*RO.T/dd).applyfunc(s.cancel)==s.zeros(16)
conic=yy*yy+4*yy*zz-2*yy-4*zz*zz-4*zz;bb=yy-1-s.I-2*zz;pp=2*(1-yy)/((1+s.I)*bb);rr=(u*(pp*pp+s.I)-s.I*(pp-1)*(pp+s.I))/(1-s.I);gb=s.groebner([conic],yy,zz,u,domain=s.QQ_I)
expected={4:1,5:(1-yy+2*zz)/2,8:yy,10:yy-zz-1,11:yy,14:zz,15:u}
for j,co in enumerate(ore):
    num=s.cancel(s.sympify(co).subs({p:pp,r:rr},simultaneous=True)-expected.get(j,0)).as_numer_denom()[0];assert gb.reduce(s.expand(num))[1]==0
assert gb.reduce(s.expand(s.cancel(pp*pp+s.I-2/bb).as_numer_denom()[0]))[1]==0
assert s.expand(conic.subs(zz,(yy-1-s.I)/2)-2*(yy-1)**2)==0 and s.expand(conic.subs(yy,1)+1+4*zz*zz)==0
print('CONIC_ORE_INVERSE_FULL_COORDINATE_PASS',flush=True)
result={'status':'PASS','scope':'Scalar +/-iI,c0,nondegenerate finite base scheme of type2+1+1. All AS-regular objects are J or the stated Jordan Ore family in its c0 domain.','primitive_cyclic_kernel_dimension':18,'principal_8_pfaffians':495,'exact_cas_steps':reports,'bad_canonical_points':badpoints,'uniform_cubic_obstructions':badfamilies,'conic_inverse':{'p':str(pp),'r':str(rr)},'classification':'J,Aut Gm^2 x Ga x C2;O_(p,r) with p!=0,1,i,p^2!=-i and r arbitrary,modulo(p,r)->(i/p,-2/p-i*r/p^2).','limitations':['The elimination steps explicitly depend on exact Singular4.4.1 replay.','Other base geometries,independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_nonreduced_211_complete_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: complete nonreduced2+1+1 scalar-quarter projection classification')
