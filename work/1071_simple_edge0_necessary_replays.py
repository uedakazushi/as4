import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
D=build_model(True,'simple3_flag_edge_eps0');base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');local={str(x):x for x in(*sv,h)};reports=[]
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
def readtargets(path):return[s.sympify(pp.replace('^','**'),locals=local)for pp in Path(path).read_text().strip().split(',')]
core=readtargets('work/1040_simple_edge_ga_scan/simple3_flag_edge_eps0_v0one_basis.txt');minus0=readtargets('work/1060_simple_edge0_boundary/simple3_flag_edge_eps0_minus_v5_0_basis.txt');minus1=readtargets('work/1060_simple_edge0_boundary/simple3_flag_edge_eps0_minus_v5_1_basis.txt');data={'core':list(map(str,core)),'minus0':list(map(str,minus0)),'minus1':list(map(str,minus1))};Path('research_inputs/scalar_quarter_finite_three_simple_edge0_necessary.json').write_text(json.dumps(data,indent=2)+'\n')
chart('global_v3',{},False,[sv[3]])
chart('v1one',{0:0,1:1,3:0,8:0},True)
chart('bothzero',{0:0,1:0,3:0},True)
chart('core',{0:1,3:0,4:0},False,core)
for ep,tt in((0,minus0),(1,minus1)):chart('minus'+str(ep),{0:1,1:1,2:0,3:0,4:0,12:0,9:-sv[5],11:1+2*sv[13],5:ep},False,tt)
Path('work/1071_simple_edge0_necessary_replay_report.json').write_text(json.dumps(reports,indent=2)+'\n');print('ALL_SIX_NECESSARY_PASS',flush=True)
