from pathlib import Path
import json,struct,time,gzip,hashlib
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('x','y'));Z=ctx.constant(0);O=ctx.constant(1);f=Path('work/4144_tzero_residual_witness.bin').open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,n,nrows,nt=[rd()for _ in range(4)];assert magic==0x41533442 and n==78 and nt==3;keys=[rd()for _ in range(n+nt)];minorrows=[struct.unpack('<Q',f.read(8))[0]for _ in range(n)];cols=[]
for j in range(n+nt):
 dd={}
 for k in range(rd()):
  row,nc=struct.unpack('<QI',f.read(12));cc={}
  for a in range(nc):
   ex,num,den=struct.unpack('<IqQ',f.read(20));cc[(ex&255,(ex>>8)&255)]=fmpq(num,den)
  dd[row]=ctx.from_dict(cc)
 cols.append(dd)
assert not f.read();functions=[]
for ss in Path('work/4145_bivariate_witness_coefficients.txt').read_text().splitlines():
 ss=ss.strip().rstrip(';')
 if ')/('in ss:
  aa,bb=ss.split(')/(',1);nn,dd=fmpq_mpoly(aa[1:],ctx),fmpq_mpoly(bb[:-1],ctx)
 else:nn,dd=fmpq_mpoly(ss,ctx),O
 assert dd;functions.append((nn,dd))
assert len(functions)==n*nt;print('PARSED_234_BIVARIATE_PROPOSALS',time.monotonic()-st,flush=True);records=[]
for target in range(nt):
 cc=functions[n*target:n*(target+1)];D=O
 for i,(num,den)in enumerate(cc):
  D*=den//D.gcd(den)
  if i%20==0:print('BIVARIATE_LCM',target,i,D.degrees(),len(D.to_dict()),time.monotonic()-st,flush=True)
 D/=D.leading_coefficient();cleared=[num*(D//den)for num,den in cc];acc={}
 for i,(col,mul)in enumerate(zip(cols[:n],cleared)):
  for row,q in col.items():acc[row]=acc.get(row,Z)+mul*q
  if i%20==0:print('EXACT_BIVARIATE_ROW_ACCUMULATION',target,i,time.monotonic()-st,flush=True)
 for row,q in cols[n+target].items():acc[row]=acc.get(row,Z)-D*q
 assert all(not q for q in acc.values()),'BIVARIATE_RECONSTRUCTION_REJECTED'
 records.append({'target_key':keys[n+target],'common_denominator':str(D),'cleared_residual_source_numerators':list(map(str,cleared)),'all_rows_checked':len(acc),'denominator_degrees':list(map(int,D.degrees()))});print('PASS_ALL_ROWS_EXACT_QQ_X_Y_RESIDUAL_MEMBERSHIP',target,D.degrees(),time.monotonic()-st,flush=True)
report={'status':'PASS_EXACT_QQ_X_Y_RESIDUAL_MEMBERSHIP_AFTER_EXACT_UNIT_PREFIX','scope':'t0plane P*L targets in originalQ15*V²+Pf495 after482exactQQconstantpivots; generic necessity only, noallclosedplane claim','source_basis_keys':keys[:n],'target_keys':keys[n:],'records':records,'source_metadata_sha256':hashlib.sha256(Path('work/4144_tzero_residual_witness_metadata.json').read_bytes()).hexdigest(),'unit_prefix_proof':json.load(open('work/4143_tzero_exact_unit_prefix.json')),'fresh_original_export_check':json.load(open('work/4146_fresh_original_tzero_source_check.json')),'seconds':time.monotonic()-st};Path('work/4148_bivariate_residual_literal.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),mtime=0));Path('work/4148_bivariate_residual_verified.json').write_text(json.dumps({'status':report['status'],'target_count':nt,'all_rows_checked':[r['all_rows_checked']for r in records],'denominator_degrees':[r['denominator_degrees']for r in records],'seconds':report['seconds']},indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
