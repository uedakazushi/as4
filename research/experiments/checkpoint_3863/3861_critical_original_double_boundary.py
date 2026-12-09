from pathlib import Path
import json,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'original_axis_QQ_descent','exec'));st=time.monotonic();alpha=[0,1,1,2,0,2,2,0,1,1,2,0];nc=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',));ug=nc.gens();qg=ug[-1];uz=nc.constant(0)
def descend(poly):
 groups={}
 for m,c in poly.to_dict().items():
  e=int(m[12])+sum(alpha[j]*int(m[j])for j in range(12));res=e%3;key=tuple(int(m[j])for j in range(12))+(e//3,);groups.setdefault(res,{})[key]=c
 assert len(groups)<=1,('mixed_mu3_weights',list(groups))
 return nc.from_dict(next(iter(groups.values()),{})),next(iter(groups),0)
F=[descend(q)[0]for q in qs+phis];Pq,pc=descend(P);Ldata=[descend(sum((fmpq_mpoly(c,param).compose(x,z,z)*v[k]for k,c in enumerate(row)),z))[0]for row in D['linear_rows']];assert all(q for q in Ldata)
report={'status':'EXACT_MU3_WEIGHT_DESCENT_NOT_CANDIDATE_EXHAUSTION','coordinate_weights_alpha':alpha,'original_equations':len(F),'P_character':pc,'three_linear_equations':list(map(str,Ldata)),'max_q_degree':max(max((int(m[-1])for m in q.to_dict()),default=0)for q in F),'seconds':time.monotonic()-st};Path('work/3861_axis_mu3_descent.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
# Now impose PROVEN threeL only as a conditional calculation; boundary coverage is a separate obligation.
un=ug[:12];one=nc.constant(1);nv=[4*qg*un[5]-6*un[7],un[1],-8*qg*un[5]+8*un[7]+6*un[9],un[3],un[4],un[5],un[6],un[7],un[8],un[9],(4*qg+3)*un[5]-4*un[7]-2*un[9],one];pol=[p.compose(*nv,qg)for p in F];PP=Pq.compose(*nv,qg)

freevars=['u5','u7','u9','u1','u3','u4','u6','u8']
probes=[]
for label,boundary,critical,budget in [('critical_double_boundary',True,True,60)]:
 if critical:
  vv=[uz if j in[4,11]else un[j]for j in range(12)];equ=[p.compose(*vv,nc.constant(fmpq(-27,4)))for p in F];satP=Pq.compose(*vv,nc.constant(fmpq(-27,4)));names=[str(un[j])for j in range(12)if j not in[4,11]];coef='0'
 else:
  vv=nv[:];vv[11]=uz if boundary else one;equ=[p.compose(*vv,qg)for p in F];satP=Pq.compose(*vv,qg);names=freevars;coef='(0,q)'
 stem='work/3861_q_'+label;lines=['ring r='+coef+',('+','.join(names)+',zp),dp;','short=0;','option(redSB);','ideal I='+','.join(str(p)for p in equ if p)+',zp*('+str(satP)+')-1;','print("Q_DESCENT_INPUT_'+label+'");','ideal G=std(I);','print("SIZE="+string(size(G)));','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','print("UNIT="+string(reduce(1,G)==0));','print("L_REMAINDERS");','ideal LL='+','.join(str(q.compose(*vv,nc.constant(fmpq(-27,4))))for q in Ldata)+';','reduce(LL,G);','print("Q_DESCENT_DONE_'+label+'");','quit;'];path=Path(stem+'.sing');path.write_text('\n'.join(lines)+'\n');tm=time.monotonic()
 try:
  with open(stem+'.txt','w')as f:rrun=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=budget)
 except subprocess.TimeoutExpired:status='TIMEOUT_NO_THEOREM'
 else:
  txt=Path(stem+'.txt').read_text();status='STRICT_QQ_FINISHED'if rrun.returncode==0 and'?'not in txt and'error'not in txt.lower()and('Q_DESCENT_DONE_'+label)in txt else'FAILED_REJECTED'
 rec={'label':label,'status':status,'seconds':time.monotonic()-tm,'scope':'Conditional3LexceptcriticaldoubleboundarywhichhasNO3Lassumed'};probes.append(rec);Path('work/3861_q_probe_report.json').write_text(json.dumps(probes,indent=2)+'\n');print(rec,flush=True)
