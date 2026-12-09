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
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_flag_axis_eps1');sv=D['symbols'];base=D['ring'];v=D['variables'];Z=D['frame'];h=s.Symbol('h');S=D['matrix'][:6,:6];P=D['pfaffian'].as_expr();Q=s.zeros(6);reports=[]
for i in range(6):
 for j in range(i+1,6):
  a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
assert(S*Q-P*s.eye(6)).applyfunc(s.expand)==s.zeros(6);assert Z[:,5]==s.eye(16)[:,15];targets=(D['matrix'][6:,:6]*Q[:,5]).applyfunc(s.expand)
def fmt(pp):
 if hasattr(pp,'ring'):return str(pp).replace('**','^')
 terms=[]
 for mon,co in s.Poly(pp,*sv,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,unit,extra_targets=None):
 substitutions={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pp):
  for j,co in substitutions.items():pp=pp.compose(v[j],co)
  return pp
 equations={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);actual=targets if extra_targets is None else s.Matrix(extra_targets)
 for j,co in su.items():actual=actual.subs(sv[j],co).applyfunc(s.expand)
 variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);'
 if unit:script+='if(reduce(poly(1),G)!=0){ERROR("Unit expected");}'
 else:script+='if(reduce(poly(1),G)!=1){ERROR("Proper control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal REDT=reduce(T,G);for(int k=1;k<=ncols(REDT);k++){if(REDT[k]!=0){ERROR("Actualsquare");}}'
 script+='ideal RED=reduce(J,G);for(int k=1;k<=ncols(RED);k++){if(RED[k]!=0){ERROR("Original");}}print("SIMPLE_FLAG_AXIS_EXACT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_simple_flag_axis_elimination',marker='SIMPLE_FLAG_AXIS_EXACT_PASS');report.update({'ordered_substitutions':[[j,str(co)]for j,co in su.items()],'unit':unit,'actual_d2_if_proper':not unit and extra_targets is None});reports.append(report)

chart('radical_necessary',{},False,[sv[0]**2,sv[8]**3,sv[9]**3,2*sv[4]+sv[5]])
chart('reduced_square',{0:0,8:0,9:0,5:-2*sv[4]},False)
certificate={'status':'PASS','scope':'Entire scalar +/-iI c0 simple3_flag_axis_eps1 projection excluded.','exact_primitive_replays':reports,'necessary_radical_conditions':'v0²=v8³=v9³=0,2v4+v5=0;hencev0=v8=v9=0 overanychar0field','actual_square':'AllsixKSQe5zero afternecessarysubstitutions,SQ=PI6,purecol5=d²','obstruction':'Finitequadraticdual cannot surject tok[D].','limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_flag_axis_excluded_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:entire simpleaxisflag excluded,two strictprimitiveQQ replays,radicalconditions andactualsquare')
