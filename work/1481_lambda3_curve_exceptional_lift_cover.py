import sys,sympy as s,json,os,subprocess,re,time
from pathlib import Path
case=sys.argv[1];u=s.Symbol('u');specs={'line_half':('line',u+s.Rational(1,2),False),'line_quad':('line',u*u+s.Rational(11,9)*u+s.Rational(4,9),False),'line_I':('line',u*u+1,True),'conic1_cubic':('conic1',u**3+s.Rational(14,5)*u*u+s.Rational(9,5)*u-s.Rational(4,5),False)};name,f,unit=specs[case];src=Path('work/1475_lambda3_'+name+'_original_canonical_lift.sing').read_text();head=src.split(';matrix LL=lift(J,TARGET)',1)[0]
if unit:head=head.split(';ideal TARGET=',1)[0]
if s.degree(f,u)==1:
 root=s.solve(f,u)[0];head=head.replace('ring T=(0,u),','ring T=0,');head=re.sub(r'\bu\b','(number('+str(s.numer(root))+')/number('+str(s.denom(root))+'))',head)
else:
 pp=s.Poly(f,u,domain=s.QQ);parts=[]
 for (e,),co in pp.terms():parts.append('(number('+str(co.p)+')/number('+str(co.q)+'))'+('*u^'+str(e)if e else''))
 minpoly='+'.join(parts);pos=head.index('dp;')+3;head=head[:pos]+'minpoly='+minpoly+';'+head[pos:]
check='if(reduce(poly(1),G)!=0){ERROR("Unitexpected");}'if unit else'ideal RED=reduce(TARGET,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Targetnotnecessary");}}';script=head+';ideal G=std(J);'+check+'print("CURVE_EXCEPTIONAL_COVER_PASS");print("VDIM");vdim(G);quit;';base='work/1481_lambda3_'+case;Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);okay=rr.returncode==0 and not rr.stderr and'?'not in rr.stdout and'CURVE_EXCEPTIONAL_COVER_PASS'in rr.stdout;print('EXCEPTIONAL_CURVE_CHECK',case,okay,'SECONDS',time.monotonic()-start,'OUT',rr.stdout[:1000],flush=True);Path(base+'_report.json').write_text(json.dumps({'scope':'QQorQQalgebraicnumberfieldallroots;canonicaltargetnecessityorunitonly','case':case,'status':'PASS'if okay else'FAILED','minpoly':str(f),'unit_only':unit,'returncode':rr.returncode},indent=2)+'\n')
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('EXCEPTIONAL_CURVE_TIMEOUT',case,flush=True)
