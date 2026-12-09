import sys,json,sympy as s,os,subprocess,time
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];low={v[0]:0,v[1]:0,v[6]:0};C=D['matrix'].subs(low);X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];B=C.extract(X,Y);N=B[:3,:3];R,*_=ring(odd,s.QQ);NR=[[R.from_expr(q)for q in row]for row in N.tolist()];DMN=DM.from_Matrix(N).convert_to(s.QQ.poly_ring(*odd));det=R.from_expr(DMN.domain.to_sympy(DMN.det()));adj=N.adjugate();Q=[R.from_expr(s.expand(q))for q in B[3:,3:]*det.as_expr()-B[3:,:3]*adj*B[:3,3:]];loc=dict(zip(map(str,v),v));even=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text())['quadratic_polynomials'];Q.extend(R.from_expr(s.expand(s.sympify(q,locals=loc).subs(low)))for q in even);P=R.from_expr(D['pfaffian'].as_expr().subs(low));assert P==det or P==-det
base='work/1528_lambda3_allzero_odd_rankthree';names=list(map(str,odd))+['z'];items=[]
for p in Q:
 if not p:continue
 den=s.ilcm(*[s.Rational(co).q for co in p.values()]);items.append(s.sstr((p*den).as_expr()).replace('**','^'))
Pden=s.ilcm(*[s.Rational(co).q for co in P.values()]);items.append('z*('+s.sstr((P*Pden).as_expr()).replace('**','^')+')-'+str(Pden));src='ring T=0,('+','.join(names)+'),dp;short=0;ideal J='+','.join(items)+';option(redSB);ideal G=std(J);print("ALLZERO_ODD_RANKTHREE_GB");dim(G);ncols(G);G;quit;';Path(base+'.sing').write_text(src);Path(base+'_data.json').write_text(json.dumps({'scope':'Necessaryoddconstraints:crossrank3,threeevenQ,Pnonzero;highfreeandactualASregularitynotyetincluded','odd':list(map(str,odd)),'Q':[s.sstr(q.as_expr())for q in Q],'P':s.sstr(P.as_expr()),'B':[[str(q)for q in row]for row in B.tolist()]},indent=2)+'\n');print('ALLZERO_ODD_INPUT','QNONZERO',sum(bool(q)for q in Q),'P',s.factor(P.as_expr()),flush=True);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=120);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr and not any(line.lstrip().startswith('?')for line in rr.stdout.splitlines());print('ALLZERO_ODD_FINISHED',rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[:1400],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('ALLZERO_ODD_TIMEOUT',flush=True)
