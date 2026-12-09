from pathlib import Path
from fractions import Fraction
import struct,gzip,hashlib,json,subprocess,sympy as S,time
k,t=S.symbols('k tau');SF=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1]
def decode(path):
 raw=gzip.open(path,'rb').read();at=0
 def rd(n):
  nonlocal at
  b=raw[at:at+n];assert len(b)==n;at+=n;return b
 def u32():return struct.unpack('<I',rd(4))[0]
 def u64():return struct.unpack('<Q',rd(8))[0]
 def text():return rd(u32()).decode()
 assert(u32(),u32())==(0x41533456,21);ns,nt=u32(),u32();cols={};lit=[]
 for j in range(ns+nt):
  key=u32();n=u32();col={}
  for _ in range(n):
   word=u64();q=Fraction(text());e=struct.unpack('<21q',rd(168));N=S.Integer(0)
   for _ in range(u32()):
    ex=u32();N+=S.Integer(text())*k**(ex&255)*t**(ex>>8)
   assert N!=0;col[word]=S.Rational(q.numerator,q.denominator)*N*S.prod(f**ee for f,ee in zip(SF,e));lit.append((key,word,e))
  cols[key]=col
 assert at==len(raw);return cols,lit,hashlib.sha256(raw).hexdigest()
def encode(cols):
 raw=bytearray(struct.pack('<IIII',0x4153344B,0,3,2))
 for key,col in cols.items():
  raw+=struct.pack('<II',key,len(col))
  for word,F in col.items():
   terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
   for(a,b),n in terms:
    text=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(text))+text
 return raw
C={10:{16:12*(k+2)*SF[4],256:k*t*(t+7)},20:{16:t*(k+7),256:k*k+t*t},30:{256:5*(2*k+1)*(k+5)*(5*k+1)*t}};C[6000]={w:S.expand(t*C[10].get(w,0)+(k-1)*C[20].get(w,0))for w in[16,256]};C[6001]={16:(k-5)*(5*k-1),256:(t-7)*(k-3)};raw=encode(C);parent=Path('/tmp/as4-research/7792_S21_gaussian_control_AS4K.bin');parent.write_bytes(raw);sha=hashlib.sha256(raw).hexdigest();exe='work/7791_S21_one_exact_unit_pivot';base='/tmp/as4-research/7792_S21_gaussian_control';subprocess.run([exe,str(parent),base,'10','16',sha],check=True,stdout=subprocess.DEVNULL);R=json.load(open(base+'_report.json'));O,lit,osh=decode(base+'_matrix.bin.gz');B,_,_=decode(base+'_literal_pivot.bin.gz');L,_,_=decode(base+'_literal_multipliers.bin.gz');assert R['targets']==2 and R['actual_target_coefficient_plusone_rejections']==2 and R['all_original_integer_cells_independently_normalized']==9;checks=0
for key,col in O.items():
 lam=L[key].get(16,0)
 for w in[16,256]:assert S.cancel(col.get(w,0)+lam*B[10].get(w,0)-C[key].get(w,0))==0;checks+=1
assert any(e[17]<0 for key,w,e in lit);subprocess.run([exe,base+'_matrix.bin.gz',base+'_second','30','256',osh],check=True,stdout=subprocess.DEVNULL);R2=json.load(open(base+'_second_report.json'));O2,_,sha2=decode(base+'_second_matrix.bin.gz');assert all(not c for c in O2.values())and R2['remaining_word_rows']==0 and R2['input_format_version']==21
negative=[]
for name,args in [('unknown_pivot',[exe,str(parent),base+'_unknown','20','16',sha]),('wrong_input_hash',[exe,str(parent),base+'_wrongSHA','10','16','0'*64])]:
 q=subprocess.run(args,capture_output=True,text=True);assert q.returncode;negative.append(name)
b=bytearray(gzip.open(base+'_matrix.bin.gz','rb').read());b[4:8]=struct.pack('<I',15);bad=base+'_wrong_format15.gz';Path(bad).write_bytes(gzip.compress(b,mtime=0));q=subprocess.run([exe,bad,base+'_wrongformat','30','256',hashlib.sha256(b).hexdigest()],capture_output=True,text=True);assert q.returncode;negative.append('old_R15_context_rejected_without_explicit_embedding')
bad=base+'_missing_trailer.gz';Path(bad).write_bytes(Path(base+'_matrix.bin.gz').read_bytes()[:-8]);q=subprocess.run([exe,bad,base+'_badtrailer','30','256',osh],capture_output=True,text=True);assert q.returncode;negative.append('S21_gzip_trailer_truncation')
Path('work/7792_S21_Gaussian_independent_control_certificate.json').write_text(json.dumps({'status':'PASS_S21_ARITHMETIC_RAW_AND_R21_SERIALIZATION_TWO_GAUSSIAN_STEPS_AND_INDEPENDENT_SYMPY_INVERSE','independent_full_cell_inverse_identities':checks,'new_kplus2_factor_inverse_exercised':True,'second_pivot_exercises_new_2kplus1_kplus5_5kplus1_units':True,'nontrivial_QQ_denominators_exercised':True,'actual_output_target_plusone_rejections':2,'second_step_all_source_target_residuals_zero':True,'negative_controls':negative},indent=2)+'\n');print('S21_GAUSSIAN_TWO_STEP_INDEPENDENT_CONTROLS_PASS',flush=True)
start=time.monotonic();args=[exe,'work/6319_three_L_residual_source.bin','/tmp/as4-research/7792_original_PL_S21_first_pivot','156','2097154','c9c9873e392edc0e4b7f754383d4db4bf966fa13582ad702514aefb2e660db53'];subprocess.run(args,check=True);R=json.load(open(args[2]+'_report.json'));assert R['known_factor_count']==21 and R['all_original_integer_cells_independently_normalized']==379205 and R['actual_target_coefficient_plusone_rejections']==3;R['independent_control_certificate']='work/7792_S21_Gaussian_independent_control_certificate.json';Path('work/7792_original_PL_S21_first_pivot_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print('ORIGINAL_PL_S21_FIRST_EXACT_UNIT_PIVOT_ALL_ZZ_PASS',R['seconds'],time.monotonic()-start,flush=True)
