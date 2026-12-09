from pathlib import Path
prefix=Path('work/3153_conditional_seven_planes_candidate.py').read_text().split("meta={'status':")[0]
exec(compile(prefix,'conditional7_polynomial_sources','exec'))
order=sorted(range(len(polys)),key=lambda i:(max(sum(m[:12])for m in polys[i].monoms()),len(polys[i]),i),reverse=False)
polys=[polys[i]for i in order];descriptors=[descriptors[i]for i in order]

from flint import fmpq_mpoly_ctx
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
script='ring R=(0,xi,eta),(v0,v2,v5,hh,v9),dp;short=0;option(redSB);ideal J='+','.join(serialize(p)for p in polys)+',hh*('+serialize(P)+')-1;ideal H=v0,v2,v5,v9^2+xi*v9+eta;print("COND7_LIFT_INPUT_READY");matrix U=lift(J,H);poly check;int i;int j;for(j=1;j<=ncols(H);j++){check=0;for(i=1;i<=ncols(J);i++){check=check+J[i]*U[i,j];}if(check!=H[j]){ERROR("BAD_CONDITIONAL7_LIFT");}print("COND7_TARGET_LIFT_PASS "+string(j));for(i=1;i<=ncols(J);i++){if(U[i,j]!=0){printf("COND7_WEIGHT %s %s %s",j,i,string(U[i,j]));}}}quit;\n';path=Path('work/3157_conditional7_QQ_lift.sing');path.write_text(script)
try:
 run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=75)
except subprocess.TimeoutExpired as exc:
 Path('work/3157_conditional7_QQ_lift_CAS.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT75\n');Path('work/3157_conditional7_QQ_lift.json').write_text(json.dumps({'status':'TIMEOUT75_NO_QQ_IDENTITIES','seconds':time.monotonic()-start},indent=2)+'\n');print('COND7_LIFT_TIMEOUT75',time.monotonic()-start,flush=True);sys.exit()
Path('work/3157_conditional7_QQ_lift_CAS.txt').write_text(run.stdout+'\nSTDERR\n'+run.stderr);assert run.returncode==0 and not any(l.lstrip().startswith('?')for l in run.stdout.splitlines())
ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');gg=ctx2.gens();LL,z0,z1,dec=make_DLC_Laurent_space(ctx2);source2=[LL(ctx2.from_dict(p.to_dict()))for p in polys]+[LL(gg[11]*ctx2.from_dict(P.to_dict())-1)];target2=[gg[0],gg[2],gg[5],gg[9]**2+gg[-2]*gg[9]+gg[-1]];names=[str(v)for v in gg];ss=s.symbols(' '.join(names));loc=dict(zip(names,ss));bad=[];records=[[]for _ in range(4)]
def native(expr):return ctx2.from_dict({tuple(map(int,m)):fmpq(str(c))for m,c in s.Poly(expr,*ss,domain=s.QQ).terms()})
for line in run.stdout.splitlines():
 if not line.startswith('COND7_WEIGHT '):continue
 _,j,i,expr=line.split(' ',3);j=int(j)-1;i=int(i)-1;num,den=s.cancel(s.sympify(expr,locals=loc)).as_numer_denom();pn=native(num);pd=native(den);assert all(not any(m[:12])for m in pd.monoms());unit=LL(pd).unit();rec={'source':i,'numerator':str(pn),'denominator':str(pd),'denominator_known_DLC_unit':unit};records[j].append(rec)
 if not unit:bad.append({'target':j,'source':i,'denominator':str(pd)})
print('COND7_QQ_LIFT_DECODED',list(map(len,records)),'nonunit_denominators',len(bad),time.monotonic()-start,flush=True)
verified=[]
for j,rr in enumerate(records):
 if any(not r['denominator_known_DLC_unit']for r in rr):continue
 answer=z0
 for r in rr:q=LL(fmpq_mpoly(r['numerator'],ctx2))*LL(fmpq_mpoly(r['denominator'],ctx2)).inverse_unit();answer=answer+q*source2[r['source']]
 assert not(answer-LL(target2[j]));verified.append(j);print('FULL_NATIVE_QQ_CONDITIONAL7_IDEAL_IDENTITY_PASS',j,time.monotonic()-start,flush=True)
report={'status':'CONDITIONAL7_ALL_FOUR_NATIVE_QQ_IDENTITIES_DLC_UNITS_PASS_NOT_FRESH_ORIGINAL_PROOF'if len(verified)==4 else'QQ_FIELD_LIFTS_WITH_UNPROCESSED_PARAMETER_DENOMINATORS','verified_targets':verified,'nonunit_denominators':bad,'weights':records,'source_descriptors':descriptors,'source_polynomials':[str(p)for p in polys]+['hh*('+str(P)+')-1'],'target_polynomials':[str(p)for p in target2],'assumed_planes':'fivePhi+model6+model10, NOT globalcandidatecoverage','seconds':time.monotonic()-start};Path('work/3157_conditional7_QQ_lift.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
