from pathlib import Path
import json,subprocess,hashlib,gzip
from fractions import Fraction
import sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')])
cols=[(10,{16:(k*k+t)/(k*(k-1)),256:(k-3)*(3*k-1)*(k+t)/t**2,4096:S.Rational(-3,7)}),(6000,{16:(k-5)*(k+t),256:(k*t+1)/(t-2)**2}),(6001,{})];raw=encode(cols,1);inp=Path('work/7389_fixture.bin');inp.write_bytes(raw);expected=hashlib.sha256(raw).hexdigest();exe='work/7389_four_more_exact_QQ_points';prefix='work/7389_control'
with open(prefix+'.txt','w')as log:subprocess.run([exe,str(inp),prefix,expected],stdout=log,stderr=subprocess.STDOUT,check=True)
r=json.load(open(prefix+'.json'));checks=0
for p in r['points']:
 K,T,ns,nt,out,rows=decodepoint(p['cache']);assert(K,T,ns,nt)==(p['kappa'],p['tau'],1,2);assert rows==[16,256,4096]and set(out)=={10,6000,6001};assert not out[6001]
 for key,col in cols:
  for word,N in col.items():assert S.Rational(out[key].get(word,0))==S.cancel(N.subs({k:K,t:T}));checks+=1
 assert hashlib.file_digest(gzip.open(p['cache'],'rb'),'sha256').hexdigest()==p['output_raw_sha256']
 assert all(F.eval({k:K,t:T}) for F in factors)
negatives=[]
def reject(label,path,sha):
 pre='work/7389_reject_'+label
 with open(pre+'.txt','w')as log:rc=subprocess.run([exe,path,pre,sha],stdout=log,stderr=subprocess.STDOUT).returncode
 assert rc!=0 and not Path(pre+'.json').exists() and not list(Path('work').glob('7389_reject_'+label+'_k*.bin.gz'))
 negatives.append(label)
reject('wrong_SHA',str(inp),'0'*64)
good=gzip.compress(raw,mtime=0);bad=bytearray(good);bad[-8]^=1;Path('work/7389_bad_crc.bin.gz').write_bytes(bad);reject('CRC','work/7389_bad_crc.bin.gz',expected)
for n in [1,8]:
 path='work/7389_missing_'+str(n)+'.bin.gz';Path(path).write_bytes(good[:-n]);reject('missing_trailer_'+str(n),path,expected)
Path('work/7389_multiple_exact_point_controls.json').write_text(json.dumps(dict(status='PASS_FOUR_POINTS_INDEPENDENT_SYMPY_ALL_RATIONAL_VALUES_ZERO_TARGET_AND_STRICT_FAILURES',positive_cell_checks=checks,zero_target_retained=True,all_known_unit_factors_nonzero=True,negative_controls=negatives,output_RAW_digests_independently_checked=True),indent=2)+'\n');print('PASS_FOUR_POINT_CONTROLS',checks,negatives,flush=True)
