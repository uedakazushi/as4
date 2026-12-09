"""Complete the scalar-quarter,c0,fat4Gorenstein projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"fat4_edim2_splitgor");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("FAT4_GOR_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='fat4_edim2_splitgor_elimination',marker='FAT4_GOR_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[1,0]=B;P[2,0]=Cc;P[3,0]=Dd;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];LI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:LI[a,rows.index(b)]if b in rows else 0);P12=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*P12).applyfunc(s.expand)==s.zeros(16,12);CP=(P12*C*P12.T).applyfunc(s.expand);new=s.Matrix([CP[a,b]for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)

# Certify equivalence to the original diagonal Gorenstein model.
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K as wedges
orig=next(r for r in json.loads((ROOT/'research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text())if r['name']=='fat4_edim2_gor');oldZ=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in orig['quadrics']],*[s.I*kk for kk in wedges]);change=s.Matrix([[1,0,0,0],[0,s.Rational(1,2),-s.I/2,0],[0,s.Rational(1,2),s.I/2,0],[0,0,0,s.Rational(1,2)]]);tensorchange=s.kronecker_product(change,change);newframe=(L*tensorchange*oldZ).applyfunc(s.expand);assert(tensorchange*oldZ-Z*newframe).applyfunc(s.expand)==s.zeros(16,12) and newframe.det()!=0
# All elementary normalizations preserve earlier conditions.
assert new[0]==sv[0]and new[1]==sv[1]and new[5]==sv[5]
def elem(param,su):return new.subs({pp:0 for pp in(B,Cc,Dd,F,H)if pp!=param}).subs(su).applyfunc(s.expand)
assert elem(F,{sv[0]:1})[2]==sv[2]+2*F
assert elem(B,{sv[0]:1})[8]==sv[8]-B
assert elem(Cc,{sv[0]:1})[9]==sv[9]-Cc
assert elem(Dd,{sv[0]:1})[10]==sv[10]-Dd
assert elem(H,{sv[5]:1})[6]==sv[6]+H
assert elem(H,{sv[1]:1})[3]==sv[3]+2*H
assert elem(F,{sv[5]:1})[7]==sv[7]-F
assert elem(Dd,{sv[5]:1})[16]==sv[16]+Dd
for inds in([0],[5],[0,5],[0,1],[0,12,15],[2,3],[2,3,4]):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)
for name,su in{
 'v0v5one':{0:1,5:1,2:0,8:0,9:0,10:0,6:0},
 'v0v1one':{0:1,5:0,1:1,2:0,8:0,9:0,10:0,3:0},
 'v5only':{0:0,1:0,5:1,6:0,7:0,16:0}}.items():verify_chart(name,su,unit=True)
# Swapping b,c covers the v0zero/v1nonzero flags.
swap=s.eye(4);swap[1,1]=swap[2,2]=0;swap[1,2]=swap[2,1]=1;SP=(L*s.kronecker_product(swap,swap)*Z).applyfunc(s.expand);SC=SP*C*SP.T;sw=s.Matrix([s.expand(SC[a,b])for a,b in D['free_pairs']]);assert sw[0]==sv[1]and sw[1]==sv[0]and sw[5]==-sv[5]
basechart={0:1,5:0,1:0,2:0,8:0,9:0,10:0};verify_chart('v0only',basechart,[sv[j]for j in(6,7,3,11,16,14,4)]+[sv[13]**2-sv[12]*sv[17],sv[12]*sv[15]*h+1])
a,b,c,eta=s.symbols('a b c eta');vals={0:1,12:a,13:b,15:c,17:b*b/a};image=new.subs({var:vals.get(j,0)for j,var in enumerate(sv)},simultaneous=True).subs({F:0,H:eta,B:eta,Cc:0,Dd:0}).applyfunc(s.cancel);assert image[13]==a*eta+b and s.cancel(image[17]-(b+a*eta)**2/a)==0
# A reusable full-fiber cubic relation factorization.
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
cubic_bound({0:1,12:1,15:1},s.QQ_I)
# The remaining allzero flag has two nonzero square-quotient obstruction coefficients.
rho=sv[2]/2-sv[6];sigma=sv[3]/2-sv[7];assert C[6,:6].subs({sv[0]:0,sv[1]:0,sv[5]:0})==s.Matrix([[0,0,0,0,0,rho]])and C[7,:6].subs({sv[0]:0,sv[1]:0,sv[5]:0})==s.Matrix([[0,0,0,0,0,sigma]])
last={0:0,1:0,5:0,6:sv[2]/2-1,7:sv[3]/2-1};x,y=sv[12],sv[11];q=2*x**4-8*x**3+8*x*x-1;S=x+y;small=S/2-1;targets=[sv[2]-S,sv[3]-S,sv[8]-x,sv[9]-y,y-2*x*x+5*x-2,q];verify_chart('allzero_base',last,targets)
yx=2*x*x-5*x+2;qx=s.Poly(q,x,domain=s.QQ_I);assert qx.is_irreducible
for denominator in(x+yx,(x+yx)/2-1,x*x-yx*yx):assert s.gcd(qx,s.Poly(denominator,x,domain=s.QQ_I)).degree()==0
su={sv[0]:0,sv[1]:0,sv[5]:0,sv[2]:S,sv[3]:S,sv[6]:small,sv[7]:small,sv[8]:x,sv[9]:y};ff=new.subs({B:0,Cc:0,Dd:0}).subs(su,simultaneous=True).applyfunc(s.expand);assert ff[10]==sv[10]+F*x+H*y and ff[13]==sv[13]+F*y+H*x
bb=elem(B,su);assert s.expand(bb[16]-sv[16]-B*small)==0
dd=elem(Dd,su);assert s.expand(dd[15]-sv[15]+Dd*S)==0
normal={**last,10:0,13:0,16:0,15:0};verify_chart('allzero_normal',normal,targets+[sv[14]-(1-S)*sv[4]])
canon={0:0,1:0,5:0,2:S,3:S,6:small,7:small,8:x,9:y,10:0,13:0,15:0,16:0,14:(1-S)*sv[4]};pp=s.expand(D['pfaffian'].as_expr().subs({sv[j]:co for j,co in canon.items()},simultaneous=True));remainder=s.rem(pp.subs(y,yx),q,x);assert s.Poly(remainder,sv[4]).degree()==1 and remainder.subs(sv[4],0)==0;factor=s.cancel(remainder/sv[4]);assert s.gcd(s.Poly(factor,x),s.Poly(q,x)).degree()==0
# Normalize v4=1;one algebraic root and its four QQ(i)-embeddings cover every component.
beta=s.Symbol('beta');root=1+s.sqrt(4+2*s.sqrt(2))/2;yr=2*root*root-5*root+2;Sr=root+yr;rr=Sr/2-1;values={2:Sr,3:Sr,4:1,6:rr,7:rr,8:root,9:yr,11:yr,12:root,14:1-Sr,17:beta};assert s.simplify(q.subs(x,root))==0;cubic_bound(values,s.QQ.algebraic_field(s.I,root).frac_field(beta))
result={'status':'PASS','scope':'Every scalar +/-iI,c0,nondegenerate Gorenstein embeddingdimension2 length4 base candidate excluded.','primitive_kernel_dimension':18,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'cubic_obstructions':[{'point':'v0=v12=v15=1,otherzero','exact_rank':42,'degree3_dimension':22},{'family':'Four roots of2x4-8x3+8x²-1,arbitrarybeta','exact_function_field_rank':42,'uniform_degree3_dimension_lower_bound':22,'coefficient_field':'QQ(i,x)(beta)','all_roots':'Irreducibility overQQ(i) supplies allfour embeddings fixing i.'}],'SS_Pfaffian_last_family_factor':str(factor),'limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.','Degenerate/empty/positivebase geometries,independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_fat4_gor_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: every scalar-quarter nondegenerate Gorenstein fat4 projection excluded')
