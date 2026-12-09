import sys,json,time,sympy as s,os,subprocess
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];r=s.Symbol('r');K=s.QQ.frac_field(r);odd=[2,3,4,5,7,8,9,10,13];R,*rv=ring([v[j]for j in odd],K);low={v[0]:0,v[1]:1,v[6]:r};high=[v[j]for j in(11,12,14)];loc=dict(zip(map(str,v),v));even=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text());q=[s.expand(s.sympify(p,locals=loc).subs(low))for p in even['quadratic_polynomials']];M=s.Matrix([[s.diff(p,x)for x in high]for p in q]);MI=DM.from_Matrix(M).convert_to(K).inv().to_list();rhs=[R.from_expr(-p.subs(dict.fromkeys(high,0)))for p in q];values={j:R(K.from_sympy(co))for j,co in((0,s.Integer(0)),(1,s.Integer(1)),(6,r))};values.update(dict(zip(odd,rv)));values.update({int(str(x)[1:]):sum((R(MI[j][k])*rhs[k]for k in range(3)),R.zero)for j,x in enumerate(high)})
def evaluate(p):
 out=R.zero
 for mon,co in p.terms():
  term=R(K.convert(co,s.QQ))
  for idx,e in enumerate(mon):
   if e:term*=values[idx]**e
  out+=term
 return out
C=[[evaluate(D['ring'].from_expr(x))for x in row]for row in D['matrix'].tolist()];X=[0,1,2,6,7,9]
for ids in combinations(X,4):
 a,b,c,d=ids;pf=C[a][b]*C[c][d]-C[a][c]*C[b][d]+C[a][d]*C[b][c]
 if pf:break
assert pf and all(not any(m)for m in pf.monoms());Y=[j for j in X if j not in ids]+[3,4,5,8,10,11];AM=DM.from_list([[C[j][k].get((0,)*9,K.zero)for k in ids]for j in ids],K);AI=AM.inv().to_list();SS=[[C[j][k]-sum((C[j][a]*R(AI[ia][ib])*C[bb][k]for ia,a in enumerate(ids)for ib,bb in enumerate(ids)),R.zero)for k in Y]for j in Y];assert SS[0][1]==0;assert all(max(map(sum,SS[a][j].monoms()),default=0)<=1 for a in range(2)for j in range(2,8));Q=[]
for a,b,c,d in combinations(range(8),4):Q.append(SS[a][b]*SS[c][d]-SS[a][c]*SS[b][d]+SS[a][d]*SS[b][c])
oddrec=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/odd_quadratics.json').read_text());Q.extend(evaluate(D['ring'].from_expr(s.sympify(p,locals=loc)))for p in oddrec['quadratic_polynomials']);P=evaluate(D['pfaffian']);print('ONEZERO_RANK4_INPUT','X4',ids,'PF4',pf,'QDEGREES',[max(map(sum,q.monoms()),default=0)for q in Q],'Pterms',len(P),flush=True);Path('work/1418_lambda3_onezero_rank4_data.json').write_text(json.dumps({'scope':'Allonezerolowsnormalizedv0zero,v1one,v6r;F=r-1nonzero','block_indices':ids,'block_Pfaffian':str(pf),'remaining_indices':Y,'constraints':list(map(str,Q)),'PfSS':str(P),'high_solutions':{str(v[j]):str(values[j])for j in(11,12,14)},'radical_cross':[[str(SS[a][j])for j in range(2,8)]for a in range(2)]},indent=2)+'\n')
def emit(q):
 out=[]
 for mon,co in q.terms():
  num,den=K.to_sympy(co).as_numer_denom();term='(number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+'))'
  for var,e in zip([str(v[j])for j in odd],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  out.append(term)
 return '+'.join(out)or '0'
characteristic=sys.argv[1]if len(sys.argv)>1 else '0';name='work/1418_lambda3_onezero_rank4_field_'+characteristic;script='ring T=('+characteristic+',r),('+','.join([str(v[j])for j in odd]+['z'])+'),dp;ideal J='+','.join([emit(q)for q in Q if q]+['z*('+emit(P)+')-1'])+';ideal G=slimgb(J);print("ONEZERO_RANK4_GB");ncols(G);G;quit;';Path(name+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(name+'.out').write_text(rr.stdout);Path(name+'.err').write_text(rr.stderr);print('ONEZERO_RANK4_CAS_DONE',rr.returncode,'SECONDS',time.monotonic()-start,'HEAD',rr.stdout[:1000],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(name+'.out').write_bytes(ex.stdout or b'');Path(name+'.err').write_bytes(ex.stderr or b'');print('ONEZERO_RANK4_TIMEOUT_NO_CONCLUSION',flush=True)
