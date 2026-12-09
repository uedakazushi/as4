from pathlib import Path
import sympy as S,struct,json,gzip,subprocess,hashlib
k,t=S.symbols('k tau');f=k-3;g=3*k-1;N1=f**2*g**3*(k+5+t);N2=f*g;N3=f**3*g**2*(t*t+k*t+1);e=[-1,2,0,-2,1,-1,0,1,-1,2,0,-1,1];zero=[0]*13;columns=[(10,[(16,'-7/11',e,N1),(256,'3/5',zero,N2)]),(11,[(4096,'1',e,N2)]),(6000,[(16,'5/13',e,N3)])];raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1))
for key,col in columns:
 raw+=struct.pack('<II',key,len(col))
 for word,q,powers,p in col:
  b=q.encode();terms=S.Poly(S.expand(p),k,t).terms();raw+=struct.pack('<QI',word,len(b))+b+struct.pack('<13q',*powers)+struct.pack('<I',len(terms))
  for (a,b),c in terms:
   z=str(c).encode();raw+=struct.pack('<II',int(a)|(int(b)<<8),len(z))+z
source=Path('work/7183_canonical_original13_fixture.bin');source.write_bytes(raw)
for exe,prefix in [('work/7181_extend_r13_to_r15_stream','work/7183_filtered_extension'),('work/7181_extend_r13_to_r15_unfiltered','work/7183_unfiltered_extension')]:
 with open(prefix+'.txt','w')as log:subprocess.run([exe,str(source),prefix],check=True,stdout=log,stderr=subprocess.STDOUT)
a=gzip.open('work/7183_filtered_extension_factorized.bin.gz','rb').read();b=gzip.open('work/7183_unfiltered_extension_factorized.bin.gz','rb').read();assert a==b;at=16;decoded={}
for _ in range(3):
 key,nr=struct.unpack_from('<II',a,at);at+=8;col={}
 for _ in range(nr):
  word,n=struct.unpack_from('<QI',a,at);at+=12;q=S.Rational(a[at:at+n].decode());at+=n;ex=struct.unpack_from('<15q',a,at);at+=120;nn,=struct.unpack_from('<I',a,at);at+=4;p=0
  for _ in range(nn):
   power,n=struct.unpack_from('<II',a,at);at+=8;c=int(a[at:at+n]);at+=n;p+=c*k**(power&255)*t**(power>>8)
  col[word]=(q,ex,p)
 decoded[key]=col
assert at==len(a)
fs=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']]
for key,col in columns:
 for word,q,e,p in col:
  nq,ne,np=decoded[key][word];old=S.Rational(q)*p;new=nq*np
  for ff,ee in zip(fs,e):old*=ff**ee
  for ff,ee in zip(fs,ne):new*=ff**ee
  assert S.cancel(old-new)==0
assert decoded[10][16][1][-2:]==(2,3)and S.expand(decoded[10][16][2]-(k+5+t))==0;assert decoded[11][4096][2]==1
with open('work/7183_inverse_control.txt','w')as log:subprocess.run(['work/7182_inverse_r15_zero_step_to_r13','work/7183_filtered_extension_factorized.bin.gz','work/7183_restored13_control.bin.gz','work/7183_inverse_control.json'],check=True,stdout=log,stderr=subprocess.STDOUT)
assert gzip.open('work/7183_restored13_control.bin.gz','rb').read()==raw
r=json.load(open('work/7183_filtered_extension_report.json'));assert r['new_factor_extraction_counts']==[7,7]and r['new_unknown_numerator_one_entries']==2 and r['actual_target_unknown_numerator_constant_plus_one_rejected']
bad=bytearray(Path('work/7183_filtered_extension_factorized.bin.gz').read_bytes());bad[-8]^=1;Path('work/7183_corrupted_crc.bin.gz').write_bytes(bad)
with open('work/7183_corrupted_crc.txt','w')as log:run=subprocess.run(['work/7182_inverse_r15_zero_step_to_r13','work/7183_corrupted_crc.bin.gz','work/7183_corrupted_output.bin.gz','work/7183_corrupted_result.json'],stdout=log,stderr=subprocess.STDOUT)
assert run.returncode!=0 and not Path('work/7183_corrupted_result.json').exists()
r={'status':'PASS_INDEPENDENT_SYMPY_ALL_RATIONAL_VALUES_SIGNED_OLD_POWERS_TWO_NEW_FACTORS_FILTERED_UNFILTERED_FULL_BYTES_INVERSE_OLD_BYTES_AND_ACTUAL_TARGET_NEGATIVE_CRC_REJECTION','all_original_actual_fixture_entries_rational_identity_checked':4,'all_original13_bytes_recovered_exactly':True,'filtered_unfiltered15_all_bytes_identical':True,'new_factor_multiplicities':[7,7],'unknown_k_plus5_plus_tau_preserved':True,'actual_target_only_plus_one_rejected':True,'corrupted_actual_compressed_input_CRC_rejected':True,'original_raw_sha256':hashlib.sha256(raw).hexdigest(),'extended_raw_sha256':hashlib.sha256(a).hexdigest(),'scope':'Stream codec/factor arithmetic controls only. No actual primarymatrix conversion or classification claim.'};Path('work/7183_stream_extension_independent_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
