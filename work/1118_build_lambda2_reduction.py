from pathlib import Path
import json
import sympy as s
v=s.symbols('v:15');h=s.Symbol('h');n=v[13];locals={str(x):x for x in(*v,h)}
components={}
curves=json.loads(Path('work/1104_lambda2_maincurves_report.json').read_text());ll=[]
for j,rec in enumerate(curves):
 vals={int(k):s.sympify(q,locals={'n':n})for k,q in rec['coordinates'].items()};eq=[v[k]-vals.get(k,0)for k in range(15)if k not in(0,2,13)];pf=(-1 if j==0 else 1)*(2*n-1)*(4*n-1)**2/4;eq.append(h*pf-1);ll.append(list(map(str,eq)))
components['main']=ll
for name in('off1','off6','single'):
 comps=[]
 for path in sorted(Path('work/1110_lambda2_low_QQ_components').glob(name+'_component*_basis.txt')):
  comps.append(list(map(str,s.sympify('['+path.read_text().strip().replace('^','**')+']',locals=locals))))
 components[name]=comps
Path('research_inputs/scalar_quarter_finite_three_simple_lambda2_reduction_components.json').write_text(json.dumps(components,indent=2)+'\n')
prefix=Path('code/verify_scalar_quarter_finite_three_simple_edge1_complete.py').read_text().split('def chart(')[0].replace('simple3_flag_edge_eps1','simple3_lambda2')
Path('code/verify_scalar_quarter_finite_three_simple_lambda2_reduction.py').write_text('''"""Full necessary reduction,not a regularity proof for the remaining M_n curve."""\n'''+prefix+'''components=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda2_reduction_components.json').read_text())
def chart(name,su,unit=False,targets=(),component_key=None):
 subs={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pp):
  for j,co in subs.items():pp=pp.compose(v[j],co)
  return pp
 eq={}
 # The fifteen bordered Pfaffians are primitive rank constraints;no cached GB is an input.
 for pp in D['bordered_generators']:
  q=sub(pp)
  if q:q=q.monic();eq[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;ideal J='+','.join(fmt(pp)for pp in eq.values())+',h*('+fmt(pf)+')-1;ideal G=slimgb(J);'
 if unit:script+='if(reduce(poly(1),G)!=0){ERROR("Unit");}'
 else:
  script+='if(reduce(poly(1),G)!=1){ERROR("Proper");}'
  if component_key:
   for j,cc in enumerate(components[component_key]):
    pp=[s.sympify(q,locals=local)for q in cc];script+='ideal C'+str(j)+'='+','.join(fmt(q)for q in pp)+';'
   expr='C0'
   for j in range(1,len(components[component_key])):expr='intersect('+expr+',C'+str(j)+')'
   script+='ideal T=std('+expr+');'
  else:script+='ideal T='+','.join(fmt(s.sympify(pp))for pp in targets)+';'
  script+='int kk;int got;intvec POW;for(int j=1;j<=ncols(T);j++){got=0;for(kk=1;kk<=4;kk++){if(reduce(T[j]^kk,G)==0){got=kk;break;}}if(got==0){ERROR("Missing necessary power");}POW[j]=got;}print("NECESSARY_POWERS");POW;'
 # Independent direction:all other primitive constraints follow after SS localization.
 allgens=[sub(pp)for pp in D['generators']];script+='ideal ORIGINAL='+','.join(fmt(pp)for pp in allgens if pp)+';ideal RED=reduce(ORIGINAL,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Full Pfaffian");}}print("SIMPLE_LAMBDA2_REDUCTION_PASS");quit;'
 report=replay(script,name,subdir='finite_three_simple_lambda2_reduction',marker='SIMPLE_LAMBDA2_REDUCTION_PASS',timeout=55);report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'unit':unit,'component_key':component_key,'power_bound':4});reports.append(report)
chart('main_v2zero',{0:1,2:0},True)
chart('main',{0:1,2:1},component_key='main')
n=sv[13];targets=[sv[j]for j in(1,2,6,9,10,12,14)]+[sv[4]-2*sv[5],sv[7]-2*n,sv[3]**2+2*sv[3]*n+2*n*n,sv[3]*sv[8]-2*sv[3]*n-4*sv[5]*n-4*n*n]
chart('low_v11one',{0:0,11:1},targets=targets)
chart('low_v2one',{0:0,11:0,12:0,2:1},True)
zero={0:0,11:0,12:0,2:0};chart('low_doublezero',zero|{5:0,3:-sv[7]/2},True)
off=[1,6,14,9,10]
for j,k in enumerate(off):chart('off'+str(k),zero|{5:1,**{q:0 for q in off[:j]},k:1},unit=k not in(1,6),component_key='off'+str(k)if k in(1,6)else None)
chart('single',zero|{5:1,**{q:0 for q in off}},component_key='single')
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda2_reduction_certificate.json').write_text(json.dumps({'status':'PRIMITIVE_PASS','scope':'Full candidate reduction;main M_n regularity still open','charts':reports},indent=2)+'\\n');print('ALL_ELEVEN_PRIMITIVE_REDUCTIONS_PASS',flush=True)
''')
