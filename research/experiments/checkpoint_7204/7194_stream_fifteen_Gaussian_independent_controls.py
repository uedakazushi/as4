from pathlib import Path
import struct,gzip,json,subprocess,hashlib,sympy as S
k,t=S.symbols('k tau');factors=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']]
def powers(**kw):
 a=[0]*15
 for i,v in kw.items():a[int(i)]=v
 return a
p0=powers(**{'13':1,'14':-1});p1=powers(**{'0':-1,'13':-1});cols=[(10,[(16,'-2/3',p0,S.Integer(1)),(256,'2',powers(),k+t+5)]),(11,[(16,'5/7',p1,k*k+t+1),(256,'-3/13',powers(**{'1':-1}),k+t+7)]),(6000,[(16,'3/11',powers(**{'14':1}),2*k+t+5),(4096,'-5/17',powers(),k+t+9)])]
raw=bytearray(struct.pack('<IIII',0x41533456,15,2,1))
for key,col in cols:
 raw+=struct.pack('<II',key,len(col))
 for w,q,e,N in col:
  b=q.encode();terms=S.Poly(N,k,t).terms();raw+=struct.pack('<QI',w,len(b))+b+struct.pack('<15q',*e)+struct.pack('<I',len(terms))
  for (a,b),c in terms:
   z=str(c).encode();raw+=struct.pack('<II',a|(b<<8),len(z))+z
src=Path('work/7194_original15_fixture.bin');src.write_bytes(raw)
def decode(data):
 at=16;ns,nt=struct.unpack_from('<II',data,8);out={}
 for j in range(ns+nt):
  key,n=struct.unpack_from('<II',data,at);at+=8;col={}
  for _ in range(n):
   w,l=struct.unpack_from('<QI',data,at);at+=12;q=S.Rational(data[at:at+l].decode());at+=l;e=struct.unpack_from('<15q',data,at);at+=120;nn,=struct.unpack_from('<I',data,at);at+=4;N=0
   for z in range(nn):
    exp,l=struct.unpack_from('<II',data,at);at+=8;c=int(data[at:at+l]);at+=l;N+=c*k**(exp&255)*t**(exp>>8)
   col[w]=q*N*S.prod(f**a for f,a in zip(factors,e))
  out[key]=col
 assert at==len(data)
 return out
old=decode(raw);prefix='work/7194_filtered_pivot'
with open(prefix+'.txt','w')as log:subprocess.run(['work/7192_stream_one_fifteen_unit_Gaussian_pivot',str(src),prefix,'10','16'],stdout=log,stderr=subprocess.STDOUT,check=True)
newbytes=gzip.open(prefix+'_factorized.bin.gz','rb').read();new=decode(newbytes);Cp=old[10];p=Cp[16]
for key in [11,6000]:
 lam=old[key].get(16,0)/p
 for word in set(old[key])|set(Cp)|set(new[key]):assert S.cancel(new[key].get(word,0)-old[key].get(word,0)+lam*Cp.get(word,0))==0
snap=decode(gzip.open(prefix+'_literal_pivot.bin.gz','rb').read());assert snap=={10:old[10]};multipliers=decode(gzip.open(prefix+'_literal_multipliers.bin.gz','rb').read())
for key in [11,6000]:assert S.cancel(multipliers[key][16]-old[key][16]/p)==0
with open('work/7194_inverse_control.txt','w')as log:subprocess.run(['work/7193_inverse_one_fifteen_unit_pivot',prefix+'_factorized.bin.gz',prefix,'work/7194_restored_parent.bin.gz','work/7194_inverse_native.json'],stdout=log,stderr=subprocess.STDOUT,check=True)
assert gzip.open('work/7194_restored_parent.bin.gz','rb').read()==raw
with open('work/7194_unknown_pivot_rejected.txt','w')as log:a=subprocess.run(['work/7192_stream_one_fifteen_unit_Gaussian_pivot',str(src),'work/7194_unknown_pivot','11','16'],stdout=log,stderr=subprocess.STDOUT)
assert a.returncode!=0 and not Path('work/7194_unknown_pivot_factorized.bin.gz').exists()
# Complete actual fixture CRC must be consumed before committing an output.
bad=bytearray(gzip.compress(raw,mtime=0));bad[-8]^=1;Path('work/7194_corrupted_fixture.bin.gz').write_bytes(bad)
with open('work/7194_corrupted_crc.txt','w')as log:a=subprocess.run(['work/7192_stream_one_fifteen_unit_Gaussian_pivot','work/7194_corrupted_fixture.bin.gz','work/7194_corrupted_crc','10','16'],stdout=log,stderr=subprocess.STDOUT)
assert a.returncode!=0 and not Path('work/7194_corrupted_crc_factorized.bin.gz').exists()
r=json.load(open(prefix+'_report.json'));assert r['actual_target_integer_plus_one_rejected_count']==1 and r['changed_columns']==2
out=dict(status='PASS_INDEPENDENT_SYMPY_EVERY_FORWARD_VALUE_LITERAL_PIVOT_MULTIPLIERS_ENTIRE_INVERSE_PARENT_BYTES_UNKNOWN_PIVOT_AND_CRC_REJECTION',fixture_raw_sha256=hashlib.sha256(raw).hexdigest(),forward_raw_sha256=hashlib.sha256(newbytes).hexdigest(),every_source_and_target_value_verified=True,negative_signed_known_powers=True,both_new_factors_used=True,unknown_factor_never_inverted=True,actual_target_integer_plus_one_rejected=True,entire_inverse_raw_bytes_identical=True,scope='Small codec/arithmetic controls, actual global primary not yet processed.');Path('work/7194_stream_Gaussian_independent_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
