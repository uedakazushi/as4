"""Exclude the final double-point containing-d flag by an exhaustive Ga cover.

High-degree orbit curves need not be classified: every surviving chart forces
an actual d² relation, contradicting finite quadratic duality.
"""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_flag_a_eps1');sv=D['symbols'];base=D['ring'];v=D['variables'];Z=D['frame'];h=s.Symbol('h');S=D['matrix'][:6,:6];P=D['pfaffian'].as_expr();Q=s.zeros(6);reports=[]
for i in range(6):
 for j in range(i+1,6):
  a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
assert(S*Q-P*s.eye(6)).applyfunc(s.expand)==s.zeros(6);assert Z[:,5]==s.eye(16)[:,15];targets=(D['matrix'][6:,:6]*Q[:,5]).applyfunc(s.expand);front=square_growth_front(D);assert list(map(str,front['forms']))==['v0','v1 + v2/2 + v4 + v5','v8']
def fmt(pp):
 if hasattr(pp,'ring'):return str(pp).replace('**','^')
 terms=[]
 for mon,co in s.Poly(pp,*sv,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,unit):
 substitutions={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pp):
  for j,co in substitutions.items():pp=pp.compose(v[j],co)
  return pp
 equations={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);actual=targets
 for j,co in su.items():actual=actual.subs(sv[j],co).applyfunc(s.expand)
 variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);'
 if unit:script+='if(reduce(poly(1),G)!=0){ERROR("Unit expected");}'
 else:script+='if(reduce(poly(1),G)!=1){ERROR("Proper control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal REDT=reduce(T,G);for(int k=1;k<=ncols(REDT);k++){if(REDT[k]!=0){ERROR("Actualsquare");}}'
 script+='ideal RED=reduce(J,G);for(int k=1;k<=ncols(RED);k++){if(RED[k]!=0){ERROR("Original");}}print("DOUBLE_FLAG_A1_EXACT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_double_flag_a1_elimination',marker='DOUBLE_FLAG_A1_EXACT_PASS');report.update({'ordered_substitutions':[[j,str(co)]for j,co in su.items()],'unit':unit,'actual_d2_if_proper':not unit});reports.append(report)
chart('first_front',front['cases'][0]['substitutions'],True);chart('last_front',front['cases'][2]['substitutions'],True)
common={0:0,8:0,1:1-sv[2]/2-sv[4]-sv[5]}
chart('v9one_generic',common|{9:1,6:0,3:0,12:0},True)
chart('v9zero_generic',common|{9:0,3:0,12:0},False)
chart('v1plusv5zero_v9one',{0:0,8:0,4:1-sv[2]/2,5:-sv[1],9:1,6:0,3:0,14:0},True)
chart('v1plusv5zero_v9one_Gzero',{0:0,8:0,4:1-sv[2]/2,5:-sv[1],9:1,6:0,3:0,10:-sv[2]},True)
chart('v1plusv5zero_v9zero',{0:0,8:0,4:1-sv[2]/2,5:-sv[1],9:0,3:0,7:0,14:0},False)
chart('v1plusv5zero_Gzero',{0:0,8:0,4:1-sv[2]/2,5:-sv[1],9:0,3:0,7:0,10:-sv[2]-sv[6]},True)
chart('v1plusv5zero_Fzero',{0:0,8:0,4:1-sv[2]/2,5:-sv[1],9:0,3:0,10:sv[2]+sv[6],14:0},True)
chart('v1zero_generic',{0:0,8:0,1:0,4:1-sv[2]/2-sv[5],3:0,7:0,12:0},False)
chart('v1zero_v2zero',{0:0,8:0,1:0,2:0,4:1-sv[5],7:0,12:0},True)
chart('v1zero_v5zero',{0:0,8:0,1:0,5:0,4:1-sv[2]/2,3:0,13:0},True)
chart('v1v2v5zero',{0:0,8:0,1:0,2:0,5:0,4:1},True)
# Exact complete-kernel actions of three projection-preserving one-parameter groups.
t=s.Symbol('t');rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();left=s.Matrix(12,16,lambda i,j:ZI[i,rows.index(j)]if j in rows else 0);actions={}
for name,entries in(('W',[(3,0,1)]),('V',[(3,1,1)]),('U',[(1,0,1),(3,2,-1)])):
 PP=s.eye(4)
 for i,j,co in entries:PP[i,j]=t*co
 TT=(left*s.kronecker_product(PP,PP)*Z).applyfunc(s.expand);assert(s.kronecker_product(PP,PP)*Z-Z*TT).applyfunc(s.expand)==s.zeros(16,12);CN=(TT*D['matrix']*TT.T).applyfunc(s.expand);nv=s.Matrix([CN[a,b]for a,b in D['free_pairs']]);M=nv.jacobian(sv);assert M*s.Matrix(sv)==nv;actions[name]=M
 assert nv[0]==sv[0] and nv[8]==sv[8]
 on=nv.subs({sv[0]:0,sv[8]:0},simultaneous=True);ell=nv[1]+nv[2]/2+nv[4]+nv[5];origell=sv[1]+sv[2]/2+sv[4]+sv[5]
 assert s.expand(ell-origell-({'W':0,'V':-t*sv[0],'U':-t*sv[0]+t*sv[8]}[name]))==0
 if name=='W':
  assert s.expand(on[12]-sv[12]-t*(sv[1]+sv[5]))==0;assert s.expand(on[14]-sv[14]-t*(sv[10]+sv[2]+sv[6]))==0
 if name=='V':
  assert s.expand(on[3]-sv[3]-t*sv[1])==0 and s.expand(on[7]-sv[7]-t*sv[5])==0;assert s.expand(on[13]-sv[13]-t*(sv[2]/2+sv[4]-sv[5]/2))==0
 if name=='U':assert s.expand(on[3]-sv[3]+t*sv[2])==0 and s.expand(on[6]-sv[6]-t*sv[9])==0
 assert all(s.expand(on[j]-sv[j])==0 for j in(1,2,4,5,9))
F=sv[1]*(sv[10]-sv[6])+sv[2]*sv[5];G=sv[10]+sv[2]+sv[6]
combined=(actions['V'].subs(t,t*sv[2]/sv[1])*actions['U']*s.Matrix(sv)).subs({sv[0]:0,sv[8]:0,sv[9]:0,sv[3]:0},simultaneous=True).applyfunc(s.cancel);assert combined[3]==0 and s.cancel(combined[7]-sv[7]-t*F/sv[1])==0
pp=P
for j,co in {0:0,8:0,4:1-sv[2]/2,5:-sv[1],9:0,3:0,10:sv[2]+sv[6]}.items():pp=s.expand(pp.subs(sv[j],co))
assert s.factor(pp+sv[1]*(sv[2]+sv[6])**2)==0
assert s.Matrix.hstack(s.Matrix(D['weights'][1]),s.Matrix(D['weights'][9])).det()==-4
certificate={'status':'PASS','scope':'Entire scalar +/-iI c0 double3_flag_a_eps1 projection excluded.','front_forms':list(map(str,front['forms'])),'exact_primitive_replays':reports,'coverage':'First/lastfrontunit;U transfers anyv8nonzero tolastfront;13totalcharts cover v1zero/nonzero,v1+v5zero/nonzero,v9zero/nonzero,F/Gzero/nonzero.','additive_actions':'W:a+d;V:b+d;U:a+b,c-d;fullframe andneeded coordinateidentities exact','coverage_F':str(F),'coverage_G':str(G),'degenerate_Fzero_pfaffian':'-v1*(v2+v6)^2 forcesGnonzero','proper_charts':'Every proper chart forcesKSQe5zero andtherefore actuald²relation;no high-degreecurveisomorphism/Koszul inference.','obstruction':'Finite quadraticdual cannot surject onto k[D].ZeroKabfront has exponential squarequotient.','limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_double_flag_a1_excluded_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:entire final doubleflag excluded,13primitive strictreplays,exhaustiveGa coverage,actualsquare')
