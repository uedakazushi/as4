from pathlib import Path
prefix=Path('work/3186_conditional_five_planes.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'native_conditional5_source_polynomials','exec'))
import ast
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
sys.setrecursionlimit(10000);ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');gg=ctx2.gens();p0=ctx2.constant(0);p1=ctx2.constant(1);envpoly=dict(zip([str(v)for v in gg],gg));helper=Path('work/3161_recover_lex_lift_native_parser.py').read_text();exec(compile(helper[helper.index('def exact('):helper.index('raw=Path(')],'native_RF_parser','exec'))
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';Fp=g[-2]*g[-1]*(g[-2]**2-4*g[-1])*(g[-1]-g[-2]+1)*(9*g[-1]-2*g[-2]**2-g[-2]+1);results=[]
for name,value in [('xi2',fmpq(2)),('xi14over13',fmpq(14,13)),('xi_equals_eta',None)]:
 sp=list(g)
 if value is None:sp[-1]=g[-2];parameter='xi'
 else:sp[-2]=ctx.constant(value);parameter='eta'
 pp=[p.compose(*sp)for p in polys];indices=[i for i,p in enumerate(pp)if p];pp=[pp[i]for i in indices];PP=P.compose(*sp);B=ctx2.from_dict(Fp.compose(*sp).to_dict());B=B/B.leading_coefficient();script='ring R=(0,'+parameter+'),(hh,v0,v2,v5,v6,v10,v9),dp;short=0;option(redSB);ideal J='+','.join(ser(p)for p in pp)+',hh*('+ser(PP)+')-1;ideal T=v6,v10;matrix U=lift(J,T);poly check;int i;int j;for(j=1;j<=2;j++){check=0;for(i=1;i<=ncols(J);i++){check=check+J[i]*U[i,j];}if(check!=T[j]){ERROR("BAD_COND5_LINE_LIFT");}print("LINE_TARGET_PASS "+string(j));for(i=1;i<=ncols(J);i++){if(U[i,j]!=0){printf("LINE_WEIGHT %s %s %s",j,i,string(U[i,j]));}}}quit;\n';path=Path('work/3214_'+name+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=30)
 except subprocess.TimeoutExpired as exc:Path('work/3214_'+name+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT30\n');results.append({'line':name,'status':'TIMEOUT30_NO_CONCLUSION'});continue
 Path('work/3214_'+name+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());records=[[]for j in range(2)]
 for line in rr.stdout.splitlines():
  if line.startswith('LINE_WEIGHT '):_,j,i,expr=line.split(' ',3);r=parse_native(expr);assert all(not any(m[:12])for m in r.d.monoms());records[int(j)-1].append((int(i)-1,r))
 sources=[ctx2.from_dict(p.to_dict())for p in pp]+[gg[11]*ctx2.from_dict(PP.to_dict())-1];targets=[gg[6],gg[10]];identities=[];extras=[]
 for j,ww in enumerate(records):
  assert ww;D=p1
  for i,r in ww:D=exact(D,D.gcd(r.d))*r.d;D=D/D.leading_coefficient()
  H=D
  while H.total_degree()>0:
   div=H.gcd(B)
   if div.total_degree()==0:break
   H=exact(H,div)
  H=H/H.leading_coefficient();weights=[{'source':i,'coefficient':str(exact(D,r.d)*r.n)}for i,r in ww];answer=sum((fmpq_mpoly(r['coefficient'],ctx2)*sources[r['source']]for r in weights),p0);assert answer==D*targets[j];assert all(not any(m[:12])for m in H.monoms())
  if H.total_degree()>0:co,factors=H.factor();extras.extend({'factor':str(f),'power':int(n)}for f,n in factors)
  identities.append({'target':j,'denominator_D':str(D),'nonunit_H':str(H),'H_degree':int(H.total_degree()),'weights':weights});print('NATIVE_QQ_CONDITIONAL5_LINE_TARGET_IDENTITY_PASS',name,j,H.total_degree(),time.monotonic()-start,flush=True)
 report={'status':'NATIVE_QQ_CONDITIONAL5_TWO_LINE_IDENTITIES_PASS','line':name,'parameter':parameter,'unit_base_B':str(B),'source_indices':indices,'source_polynomials':[str(p)for p in sources],'target_polynomials':[str(p)for p in targets],'identities':identities,'unprocessed_nonunit_factors':extras,'all_closed_line_covered_without_finite_values':not extras,'seconds':time.monotonic()-start};Path('work/3214_'+name+'_identities.json').write_text(json.dumps(report,indent=2)+'\n');results.append({'line':name,'status':report['status'],'H_degrees':[r['H_degree']for r in identities],'finite_factors':sorted(set(r['factor']for r in extras))});print('CONDITIONAL5_LINE_LIFT_RESULT',results[-1],time.monotonic()-start,flush=True);Path('work/3214_conditional5_three_line_lifts_summary.json').write_text(json.dumps({'results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
