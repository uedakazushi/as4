from pathlib import Path
import json,gzip,time,sys,subprocess,os
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prime=int(sys.argv[1])if len(sys.argv)>1 else 998244353;prefix=sys.argv[2]if len(sys.argv)>2 else'work/3612_reduced_PML_prime1';D=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));keys=json.load(open('work/3447_corrected_scalar_unit_precondition.json'))['remaining_source_keys'];assert len(keys)==1608;ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('ell',),ordering='lex');g=ctx.gens();pf=[fmpq_mpoly(q,ctx)for q in D['pf']];P=fmpq_mpoly(D['P'],ctx);forms=[fmpq_mpoly(q,ctx)for q in D['forms']];h,r=divmod(forms[12],forms[8]);assert not r and all(not any(m[:12])for m in h.monoms());assert forms[12]**2==h*h*forms[8]**2;selected=[j for j in range(14)if j!=12];ps=[pf[k//12]*g[k%12]for k in keys]+[P*forms[j]**2 for j in selected];ds=[]
for q in ps:
 dd={}
 for m,c in q.to_dict().items():dd.setdefault(tuple(map(int,m[:12])),{})[int(m[-1])]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 ds.append(dd)
mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};entries=sum(len(dd)for dd in ds)
with open(prefix+'.coo','w')as f:
 f.write(f'{prime} {len(ds)} {len(mons)} {entries}\n')
 for i,dd in enumerate(ds):
  for m,co in dd.items():f.write(f'{i} {where[m]} {max(co)+1} '+' '.join(str(co.get(k,0))for k in range(max(co)+1))+'\n')
meta={'status':'EXACT_QQ_INPUT_REDUCED_BEFORE_FINITE_FIELD_PROBE','prime':prime,'sources':len(keys),'targets':len(selected),'target_original_form_indices':selected,'dropped_target_index':12,'dropped_linear_form_equals_factor_times_retained_index8':str(h),'drop_verified_exact_QQ':True,'rows':len(ds),'columns':len(mons),'entries':entries,'seconds_input':time.monotonic()-st};Path(prefix+'_input.json').write_text(json.dumps(meta,indent=2)+'\n');print('REDUCED_PML_INPUT_READY',meta,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
try:
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/3432_pml_canonical_four_threads',prefix+'.coo',prefix+'.out',str(len(keys))],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=450)
except subprocess.TimeoutExpired:status='TIMEOUT450_NO_QQ_CONCLUSION'
else:status='GF_KERNEL_COMPLETED_NOT_QQ_PROOF'if r.returncode==0 else'FAILED_NO_ADOPTION'
meta.update(status=status,seconds_total=time.monotonic()-st);Path(prefix+'_run.json').write_text(json.dumps(meta,indent=2)+'\n');print('REDUCED_PML_DONE',meta,flush=True)
