from pathlib import Path
import json,time,os,subprocess
from flint import fmpq_mpoly,fmpq_mpoly_ctx
start=time.monotonic();initial=json.loads(Path('work/2916_polynomial_cubic_module_basis.json').read_text());assert initial['status']=='PASS_EXACT_QQ_POLYNOMIAL_PARAMETER_MODULE_BASIS';mons=initial['compact_monomials'];ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='lex');pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');g=ctx.gens();raw=initial['output'];rounds=[];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def parse(output):
 dd={}
 for line in output.splitlines():
  if not line.startswith('GBEQ '):continue
  _,j,k,co=line.split(' ',3);j=int(j);k=int(k);terms=dd.setdefault(j,{})
  for pm,c in fmpq_mpoly(co,pc).to_dict().items():terms[tuple(mons[k-1])+pm]=c
 return [ctx.from_dict(dd[j])for j in sorted(dd)]
def modser(p):
 dd={};where={tuple(m):k for k,m in enumerate(mons)}
 for m,c in p.to_dict().items():
  k=where[m[:12]];dd.setdefault(k,[]).append('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else''))
 return '+'.join('('+'+'.join(v)+')*gen('+str(k+1)+')'for k,v in sorted(dd.items()))
for rnd in range(1,7):
 basis=parse(raw);next_basis=[];valuations=[]
 for p in basis:
  ep=int(min(m[-1]for m in p.to_dict()));valuations.append(ep);p=p//g[-1]**ep;p=p/p.leading_coefficient();next_basis.append(p)
 rec={'round':rnd,'basis_count':len(basis),'removed_eta_powers':valuations,'terms':sum(len(p)for p in next_basis),'max_parameter_degree':max(int(m[-1]+m[-2])for p in next_basis for m in p.to_dict()),'equations':[str(p)for p in next_basis]};rounds.append(rec);print('ETA_SATURATED_MODULE_ROUND',rnd,len(basis),valuations,rec['terms'],rec['max_parameter_degree'],time.monotonic()-start,flush=True)
 if not any(valuations):break
 source='ring R=0,(xi,eta),dp;short=0;option(redSB);module M='+','.join(modser(p)for p in next_basis)+';module G=std(M);print("SATURATED_PARAMETER_MODULE_READY");int j;int k;for(j=1;j<=ncols(G);j++){for(k=1;k<='+str(len(mons))+';k++){if(G[j][k]!=0){printf("GBEQ %s %s %s",j,k,string(G[j][k]));}}}module V=reduce(G,std(M));if(size(V)==0){print("SATURATED_PARAMETER_MODULE_PASS");}quit;\n';path=Path('work/2918_eta_saturated_cubic_module_'+str(rnd)+'.sing');path.write_text(source)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=30)
 except subprocess.TimeoutExpired:rec['CAS_status']='TIMEOUT';break
 valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'SATURATED_PARAMETER_MODULE_PASS'in rr.stdout.splitlines();rec.update(CAS_status='PASS'if valid else'FAIL',output=rr.stdout,stderr=rr.stderr)
 if not valid:break
 raw=rr.stdout
Path('work/2918_eta_saturated_cubic_module.json').write_text(json.dumps({'status':'EXACT_QQ_ETA_UNIT_PARAMETER_MODULE_SIMPLIFICATION','rounds':rounds,'seconds':time.monotonic()-start},indent=2)+'\n')
