import sys,json,sympy as s,time,os,subprocess
from pathlib import Path
from itertools import combinations
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
name=sys.argv[1];D=build_model(False,'simple3_lambda3');v=D['symbols'];r,l=s.symbols('r ell');loc=dict(zip(map(str,v),v));loc.update({'r':r,'ell':l});atlas=json.loads(Path('work/1428_lambda3_onezero_rankone_cross_atlas_report.json').read_text())['cases'];case=next(q for q in atlas if q['case']==name);K=s.QQ.frac_field(l)if name=='finite_generic'else s.QQ;free=[loc[q]for q in case['free']]+[v[11],v[12],v[14]];R,*rv=ring(free,K);sol={loc[k]:s.sympify(q,locals=loc).subs(r,1)for k,q in case['solutions'].items()};values={0:R.zero,1:R.one,6:R.one};values.update({int(str(q)[1:]):g for q,g in zip(free,rv)})
for var,q in sol.items():values[int(str(var)[1:])]=R.from_expr(q)
def evaluate(p):
 out=R.zero
 for mon,co in p.terms():
  term=R(K.convert(co,s.QQ))
  for idx,e in enumerate(mon):
   if e:term*=values[idx]**e
  out+=term
 return out
C=[[evaluate(D['ring'].from_expr(q))for q in row]for row in D['matrix'].tolist()];ids=[0,1,2,9];Y=[6,7,3,4,5,8,10,11];A=DM.from_list([[C[j][k].get((0,)*7,K.zero)for k in ids]for j in ids],K);AI=A.inv().to_list();S=[[C[j][k]-sum((C[j][a]*R(AI[ia][ib])*C[b][k]for ia,a in enumerate(ids)for ib,b in enumerate(ids)),R.zero)for k in Y]for j in Y];Q=[]
for a,b,c,d in combinations(range(8),4):Q.append(S[a][b]*S[c][d]-S[a][c]*S[b][d]+S[a][d]*S[b][c])
for kind in('odd_quadratics','even_quadratics'):
 data=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+kind+'.json').read_text());Q.extend(evaluate(D['ring'].from_expr(s.sympify(q,locals=loc)))for q in data['quadratic_polynomials'])
P=evaluate(D['pfaffian']);folder='work/1473_lambda3_onezero_F0_'+name;Path(folder+'_data.json').write_text(json.dumps({'scope':'OnezeroF0:r1rank4Schurandcrossatlas;high3unsolved','free':list(map(str,free)),'constraints':[s.sstr(q.as_expr())for q in Q],'P':s.sstr(P.as_expr())},indent=2)+'\n')
def emit(q):
 out=[]
 for mon,co in q.terms():
  num,den=K.to_sympy(co).as_numer_denom();term='(number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+'))'
  for var,e in zip(free,mon):
   if e:term+='*'+str(var)+('^'+str(e)if e!=1 else '')
  out.append(term)
 return '+'.join(out)or'0'
field='(0,ell)'if name=='finite_generic'else'0';script='ring T='+field+',('+','.join(list(map(str,free))+['z'])+'),dp;short=0;ideal J='+','.join([emit(q)for q in Q if q]+['z*('+emit(P)+')-1'])+';ideal G=slimgb(J);print("F0_ONEZERO_ATLAS_GB");dim(G);ncols(G);G;quit;';Path(folder+'.sing').write_text(script);print('F0_ONEZERO_INPUT',name,'QNONZERO',sum(bool(q)for q in Q),'Pterms',len(P),flush=True);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',folder+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(folder+'.out').write_text(rr.stdout);Path(folder+'.err').write_text(rr.stderr);print('F0_ONEZERO_RESULT',name,rr.returncode,'SECONDS',time.monotonic()-start,'HEAD',rr.stdout[:1400],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(folder+'.out').write_bytes(ex.stdout or b'');Path(folder+'.err').write_bytes(ex.stderr or b'');print('F0_ONEZERO_TIMEOUT',name,flush=True)
