from pathlib import Path
import json,gzip,pickle,sys,time,os,subprocess
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,nmod_mat
from importlib import import_module
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();codec=import_module('2977_native_polynomial_binary');rows=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['source_count']+h['target_count']):p,x,e,loc=pickle.load(st);rows.append(codec.unpack_polynomial(p,ctx))
 assert pickle.load(st)['complete']
n=h['source_count'];target_indices=[0,1,2,3,4,8,9];sources=rows[:n];targets=[rows[n+j]for j in target_indices]
def groups(p):
 d={}
 for m,c in p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
 return {m:ctx.from_dict(dd)for m,dd in d.items()}
SG=[groups(p)for p in sources];TG=[groups(p)for p in targets];mons=sorted(set(m for dd in SG+TG for m in dd));where={m:i for i,m in enumerate(mons)};prime=1000000007;A=nmod_mat(len(mons),n,prime)
for j,dd in enumerate(SG):
 for m,p in dd.items():
  value=0
  for ex,c in p.to_dict().items():value=(value+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(3,int(ex[-2]),prime)*pow(5,int(ex[-1]),prime))%prime
  A[where[m],j]=value
R,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 cols.append(j);j+=1
assert rank==58,rank
SG=[SG[j]for j in cols]
def vector(dd):return '+'.join('('+str(p)+')*gen('+str(where[m]+1)+')'for m,p in dd.items())or'0'
script='ring R=(0,xi,eta),(zz),(c,dp);short=0;option(redSB);module M='+','.join(vector(dd)for dd in SG)+';module Targets='+','.join(vector(dd)for dd in TG)+';print("GENERIC_COEFFICIENT_MODULE_READY");module G=std(M);print("GENERIC_COEFFICIENT_MODULE_GB "+string(ncols(G)));int j;int i;vector rem;for(j=1;j<=7;j++){rem=reduce(Targets[j],G);if(rem==0){print("GENERIC_TARGET_MEMBER "+string(j));}else{print("GENERIC_TARGET_NONMEMBER "+string(j));}}quit;\n'
path=Path('work/3170_generic_coefficient_field_module.sing');path.write_text(script);print('GENERIC_QQ_COEFFICIENT_MODULE_PREPARED',rank,len(mons),len(script),time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
meta={'status':'PREPARED','selected_source_columns':cols,'original_projection':'3140-small594','target_indices':target_indices,'ambient_columns':len(mons),'source_count':rank}
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=60);Path('work/3170_generic_coefficient_field_module_CAS.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());meta.update(status='COEFFICIENT_FIELD_MODULE_COMPLETE_NOT_CLOSED_PARAMETER_PROOF',CAS_results=[l for l in rr.stdout.splitlines()if l.startswith('GENERIC_')])
except subprocess.TimeoutExpired as exc:Path('work/3170_generic_coefficient_field_module_CAS.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT60\n');meta['status']='QQ_TWO_PARAMETER_COEFFICIENT_FIELD_TIMEOUT60_NO_CONCLUSION'
meta['seconds']=time.monotonic()-start;Path('work/3170_generic_coefficient_field_module.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta['status'],time.monotonic()-start,flush=True)
