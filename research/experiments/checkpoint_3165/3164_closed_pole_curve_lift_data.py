from pathlib import Path
prefix=Path('work/3153_conditional_seven_planes_candidate.py').read_text().split("meta={'status':")[0]
exec(compile(prefix,'conditional7_source_polynomials','exec'))
import ast
from flint import fmpq_mpoly_ctx
sys.setrecursionlimit(10000);ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');gg=ctx2.gens();p0=ctx2.constant(0);p1=ctx2.constant(1);envpoly=dict(zip([str(v)for v in gg],gg));helper=Path('work/3161_recover_lex_lift_native_parser.py').read_text();exec(compile(helper[helper.index('def exact('):helper.index("raw=Path(")],'native_rational_parser_defs','exec'))
Fp=g[-2]*g[-1]*(g[-2]**2-4*g[-1])*(g[-1]-g[-2]+1)*(9*g[-1]-2*g[-2]**2-g[-2]+1)
cases=[('h1_xi_half',None,None),('h2_eta_line',(2*g[-2]-1)/3,ctx.constant(1)),('h3_eta_rational',-(2*g[-2]-1),g[-2]-5),('h4_eta_rational',g[-2]*(2*g[-2]-1),g[-2]+4),('h5_eta_rational',3*(3*g[-2]-4)*(g[-2]-1),5*g[-2]-4)]
def curve(p,name,n,d):
 if name=='h1_xi_half':sp=list(g);sp[-2]=ctx.constant(fmpq(1,2));return p.compose(*sp)
 power=int(p.degrees()[-1]);groups={}
 for m,c in p.to_dict().items():ae=int(m[-1]);groups.setdefault(ae,{})[m[:-1]+(0,)]=c
 return sum((ctx.from_dict(dd)*n**ae*d**(power-ae)for ae,dd in groups.items()),ctx.constant(0))
def residual(d,B):
 p=d
 while p.total_degree()>0:
  g0=p.gcd(B)
  if g0.total_degree()==0:break
  p=exact(p,g0)
 return p/p.leading_coefficient()
results=[]
for number,(name,num,den)in enumerate(cases):
 ps=[curve(p,name,num,den)for p in polys];pp=curve(P,name,num,den);indices=[i for i,p in enumerate(ps)if p];ps=[ps[i]for i in indices];qcur=curve(Q,name,num,den);field='(0,eta)'if name=='h1_xi_half'else'(0,xi)';B0=curve(Fp,name,num,den)
 if den is not None:B0=B0*den
 BB=ctx2.from_dict(B0.to_dict());assert BB;BB=BB/BB.leading_coefficient();script='ring R='+field+',(hh,v0,v2,v5,v9),dp;short=0;option(redSB);ideal J='+','.join(serialize(p)for p in ps)+',hh*('+serialize(pp)+')-1;ideal H=v0,v2,v5,'+serialize(qcur)+';matrix U=lift(J,H);poly check;int i;int j;for(j=1;j<=4;j++){check=0;for(i=1;i<=ncols(J);i++){check=check+J[i]*U[i,j];}if(check!=H[j]){ERROR("BAD_POLE_CURVE_LIFT");}print("CURVE_TARGET_LIFT_PASS "+string(j));for(i=1;i<=ncols(J);i++){if(U[i,j]!=0){printf("CURVE_WEIGHT %s %s %s",j,i,string(U[i,j]));}}}quit;\n';path=Path('work/3164_'+name+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=20)
 except subprocess.TimeoutExpired as exc:Path('work/3164_'+name+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT20\n');results.append({'curve':name,'status':'TIMEOUT20_NO_RESULT'});continue
 Path('work/3164_'+name+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());records=[[]for _ in range(4)]
 for line in rr.stdout.splitlines():
  if not line.startswith('CURVE_WEIGHT '):continue
  _,j,i,expr=line.split(' ',3);rat=parse_native(expr);assert all(not any(m[:12])for m in rat.d.monoms());records[int(j)-1].append((int(i)-1,rat))
 ss=[ctx2.from_dict(p.to_dict())for p in ps]+[gg[11]*ctx2.from_dict(pp.to_dict())-1];tt=[gg[0],gg[2],gg[5],ctx2.from_dict(qcur.to_dict())];identities=[];extra=[]
 for j,ww in enumerate(records):
  assert ww;H=p1;res=[]
  for i,r in ww:h=residual(r.d,BB);res.append(h);H=exact(H,H.gcd(h))*h;H=H/H.leading_coefficient()
  answer=RF(p0);weights=[]
  for (i,r),h in zip(ww,res):
   ud=exact(r.d,h);assert residual(ud,BB).total_degree()==0;rn=exact(H,h)*r.n;w=RF(rn,ud);answer=answer.add(w.mul(RF(ss[i])));weights.append({'source':i,'numerator':str(rn),'unit_denominator':str(ud)})
  assert not answer.add(RF(H*tt[j]),True).normalize().n;identities.append({'target':j,'multiplier':str(H),'multiplier_degree':int(H.total_degree()),'weights':weights})
  if H.total_degree()>0:
   co,fac=H.factor();extra.extend({'factor':str(f),'power':int(n)}for f,n in fac)
  print('FULL_NATIVE_QQ_POLE_CURVE_IDENTITY_PASS',name,j,H.total_degree(),time.monotonic()-start,flush=True)
 report={'status':'ALL_FOUR_QQ_POLE_CURVE_CLEARED_IDENTITIES_PASS','curve':name,'parameter':'eta'if name=='h1_xi_half'else'xi','unit_polynomial_B':str(BB),'numerator_eta':None if num is None else str(num),'denominator_eta':None if den is None else str(den),'surviving_original_generator_indices':indices,'source_polynomials':[str(p)for p in ps]+['hh*('+str(pp)+')-1'],'target_polynomials':[str(t)for t in tt],'identities':identities,'unprocessed_nonunit_factors':extra,'all_closed_curve_covered_without_extra_values':all(i['multiplier_degree']==0 for i in identities),'seconds':time.monotonic()-start};Path('work/3164_'+name+'_identities.json').write_text(json.dumps(report,indent=2)+'\n');results.append({'curve':name,'status':report['status'],'extra_factor_degrees':[int(fmpq_mpoly(r['factor'],ctx2).total_degree())for r in extra],'all_closed_curve_covered':report['all_closed_curve_covered_without_extra_values']});print('POLE_CURVE_LIFT_SUMMARY',results[-1],time.monotonic()-start,flush=True);Path('work/3164_pole_curve_lift_summary.json').write_text(json.dumps({'status':'EXACT_QQ_POLE_CURVE_IDENTITY_DATA','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
