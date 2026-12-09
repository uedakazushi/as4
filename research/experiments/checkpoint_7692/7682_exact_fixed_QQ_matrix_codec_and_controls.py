from pathlib import Path
from fractions import Fraction
import gzip,struct,hashlib,json,subprocess,runpy,sympy as S

def decode_fixed_QQ_matrix(path):
 raw=gzip.open(path,'rb').read();at=0
 def rd(n):
  nonlocal at
  v=raw[at:at+n];assert len(v)==n;at+=n;return v
 def u32():return struct.unpack('<I',rd(4))[0]
 def u64():return struct.unpack('<Q',rd(8))[0]
 def integer():return int(rd(u32()).decode())
 assert(u32(),u32())==(0x41533455,5);k=struct.unpack('<q',rd(8))[0];m,ns,nt=u32(),u32(),u32();words=[u64()for _ in range(m)];sf=[list(struct.unpack('<qq',rd(16)))for _ in range(6)];cols=[]
 for j in range(ns+nt):
  key=u32();scale=list(struct.unpack('<6q',rd(48)));values=[]
  for row in range(m):
   den=integer();assert den>0;n=u32();numerator=[integer()for _ in range(n)];assert not numerator or numerator[-1];values.append((den,numerator))
  cols.append(dict(key=key,role='source'if j<ns else'target',scale=scale,values=values))
 assert at==len(raw)
 return dict(kappa=k,rows=m,sources=ns,targets=nt,word_rows=words,known_linear_factors=sf,columns=cols,raw_sha256=hashlib.sha256(raw).hexdigest(),raw_bytes=len(raw))
if __name__=='__main__':
 h=Path('work/7664_fixed_GF_export_independent_controls.py').read_text();exec(h[:h.index('files={}')]);files={}
 for name in ['parent','B1','B2','L1','L2']:
  file='work/7664_'+name+'.bin.gz';files[name]=(file,hashlib.sha256(gzip.open(file,'rb').read()).hexdigest())
 prefix='/tmp/as4-research/7682_exact_QQ_control';args=['work/7681_export_exact_fixed_kappa5_QQ_polynomial_matrix',files['parent'][0],'work/7664_control_rows.txt',files['B1'][0],files['B1'][1],files['B2'][0],files['B2'][1],files['L1'][0],files['L1'][1],files['L2'][0],files['L2'][1],prefix,files['parent'][1]]
 q=subprocess.run(args,capture_output=True,text=True);Path('work/7682_control_native.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr
 A=decode_fixed_QQ_matrix(prefix+'_matrix.bin.gz');assert(A['kappa'],A['rows'],A['sources'],A['targets'])==(5,2,2,2);SF=[t,t-2,t-4,36-5*t,10*t-24,26*t+24];checks=0
 for c,(key,C)in zip(A['columns'],base):
  assert c['key']==key;scale=S.prod(F**e for F,e in zip(SF,c['scale']))
  for j,w in enumerate([16,256]):
   expected=S.cancel(scale*(C.get(w,0)-L1[key]*B1[w]-L2[key]*B2[w]).subs(k,5));den,N=c['values'][j];actual=sum(S.Rational(n,den)*t**i for i,n in enumerate(N));assert S.cancel(actual-expected)==0,(key,w,actual,expected);checks+=1
 assert all(not N for den,N in A['columns'][1]['values'])and all(not N for den,N in A['columns'][2]['values']);negative=[]
 for name,idx in [('parent',12),('B1',4),('B2',6),('L1',8),('L2',10)]:
  a=args.copy();a[idx]='0'*64;a[11]=prefix+'_wrong_'+name;q=subprocess.run(a,capture_output=True,text=True);assert q.returncode!=0;negative.append('wrong_'+name+'_RAW_SHA')
 for n in [1,8]:
  file=prefix+'_missing_trailer'+str(n)+'.gz';Path(file).write_bytes(Path(files['parent'][0]).read_bytes()[:-n]);a=args.copy();a[1]=file;a[11]=prefix+'_reject_trailer'+str(n);q=subprocess.run(a,capture_output=True,text=True);assert q.returncode!=0;negative.append('missing_trailer'+str(n))
 cert=dict(status='PASS_EXACT_FIXED_KAPPA5_QQ_POLYNOMIAL_EXPORT_INDEPENDENT_SYMPY_AND_ALL_INPUT_PINS',independent_exact_polynomial_cells=checks,specialized_zero_source_and_target=True,negative_controls=negative,scope='Independent small exact fixtures only; actual QQ presentation and target source membership still require verification.');Path('work/7682_exact_QQ_export_control_certificate.json').write_text(json.dumps(cert,indent=2)+'\n');print(cert['status'],flush=True)
