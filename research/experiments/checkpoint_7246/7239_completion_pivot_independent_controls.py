from pathlib import Path
import struct,gzip,json,subprocess,hashlib,sympy as S
k,t=S.symbols('k tau');factors=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];cols=[(10,[(16,k+2),(256,k+t+5)]),(11,[(16,2*k+1),(4096,k*k+t+2)]),(6000,[(16,3*k+t+7),(256,k+t+9)])];raw=bytearray(struct.pack('<IIII',0x41533456,15,2,1))
for key,col in cols:
 raw+=struct.pack('<II',key,len(col))
 for w,N in col:
  terms=S.Poly(N,k,t).terms();raw+=struct.pack('<QI',w,1)+b'1'+struct.pack('<15q',*([0]*15))+struct.pack('<I',len(terms))
  for(a,b),c in terms:
   z=str(c).encode();raw+=struct.pack('<II',a|(b<<8),len(z))+z
src=Path('work/7239_nonunit_sources_fixture.bin');src.write_bytes(raw);weights=Path('work/7239_completion_weights.txt');weights.write_text('1 16 0 2\n10 2/3 '+' '.join(['0']*15)+'\n11 -1/3 '+' '.join(['0']*15)+'\n')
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
old=decode(raw);prefix='work/7239_completion_and_pivot_control'
for pref,extra in [('work/7239_prepare_control',['prepare-only']),(prefix,[])]:
 with open(pref+'.txt','w')as log:subprocess.run(['work/7236_completion_then_one_R15_unit_pivot',str(src),pref,'10','16',str(weights),*extra],stdout=log,stderr=subprocess.STDOUT,check=True)
assert not Path('work/7239_prepare_control_factorized.bin.gz').exists();assert gzip.open('work/7239_prepare_control_literal_pivot.bin.gz','rb').read()==gzip.open(prefix+'_literal_pivot.bin.gz','rb').read()
newbytes=gzip.open(prefix+'_factorized.bin.gz','rb').read();new=decode(newbytes);Cp={w:S.Rational(2,3)*old[10].get(w,0)-S.Rational(1,3)*old[11].get(w,0)for w in set(old[10])|set(old[11])};assert S.expand(Cp[16]-1)==0
for key in [11,6000]:
 lam=old[key].get(16,0)
 for w in set(old[key])|set(Cp)|set(new[key]):assert S.cancel(new[key].get(w,0)-old[key].get(w,0)+lam*Cp.get(w,0))==0
assert decode(gzip.open(prefix+'_original_destination.bin.gz','rb').read())=={10:old[10]};snapshot=decode(gzip.open(prefix+'_literal_pivot.bin.gz','rb').read())[10]
for w in Cp:assert S.cancel(snapshot[w]-Cp[w])==0
assert S.cancel((Cp[16]+S.Rational(1,3)*old[11][16])/S.Rational(2,3)-old[10][16])==0
with open('work/7239_inverse_control.txt','w')as log:subprocess.run(['work/7237_inverse_completion_then_R15_unit_pivot',prefix+'_factorized.bin.gz',prefix,'work/7239_restored_parent.bin.gz','work/7239_inverse_native.json'],stdout=log,stderr=subprocess.STDOUT,check=True)
assert gzip.open('work/7239_restored_parent.bin.gz','rb').read()==raw
bad=Path('work/7239_wrong_completion_weights.txt');bad.write_text(weights.read_text().replace('-1/3','-1/2'))
with open('work/7239_wrong_weights.txt','w')as log:p=subprocess.run(['work/7236_completion_then_one_R15_unit_pivot',str(src),'work/7239_wrong_weights','10','16',str(bad)],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and not Path('work/7239_wrong_weights_factorized.bin.gz').exists()
r=json.load(open(prefix+'_report.json'));assert r['completion_used']and r['completion_known_unit_determinant']and r['completion_actual_cell_plus_one_rejected']and r['completion_ZZ_rows']==3 and r['actual_target_integer_plus_one_rejected_count']==1
out=dict(status='PASS_INDEPENDENT_SYMPY_FULL_ACTUAL_COMPLETION_AND_GAUSSIAN_VALUES_DISTINCT_ORIGINAL_DESTINATION_SNAPSHOT_ENTIRE_INVERSE_PARENT_BYTES_PREPARE_CONTROL_AND_WRONG_WEIGHTS_REJECTION',original_raw_sha256=hashlib.sha256(raw).hexdigest(),child_raw_sha256=hashlib.sha256(newbytes).hexdigest(),source_pivot_entries_initially_unknown_nonunits=['k+2','2*k+1'],completion_weights=['2/3','-1/3'],known_unit_determinant='2/3',all_source_target_forward_rational_values_independently_checked=True,original_destination_differs_from_combined_pivot=True,entire_original_parent_raw_bytes_restored=True,actual_combined_nonpivot_cell_plus_one_rejected=True,actual_target_plus_one_rejected=True,wrong_known_unit_weights_rejected=True,scope='Small independent codec/completion controls only; actualeight-sourceglobalcompletionnotyetapplied.');Path('work/7239_completion_pivot_independent_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
