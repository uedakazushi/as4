from pathlib import Path
import struct,gzip,hashlib,json,subprocess,sympy as S
exec(Path('work/7792_S21_Gaussian_independent_controls_and_actual.py').read_text().split('C={10:')[0])
base='/tmp/as4-research/7876_row_projection';prod='work/7874_stream_S21_unit_row_projection';ver='work/7875_verify_restore_S21_unit_row_projection'
def txt(s):
 b=str(s).encode();return struct.pack('<I',len(b))+b
def item(w,F,q=1,e=None):
 e=e or [0]*21;terms=S.Poly(F,k,t,domain='ZZ').terms();b=struct.pack('<Q',w)+txt(q)+struct.pack('<21q',*e)+struct.pack('<I',len(terms))
 for (a,c),n in terms:b+=struct.pack('<I',a|(c<<8))+txt(n)
 return b
def matrix(cols,ns):
 b=struct.pack('<IIII',0x41533456,21,ns,len(cols)-ns)
 for key,c in cols.items():
  c={w:S.expand(f)for w,f in c.items()if f!=0};b+=struct.pack('<II',key,len(c))
  for w,f in sorted(c.items()):b+=item(w,f)
 return b
def save(p,b):Path(p).write_bytes(gzip.compress(b,mtime=0));return hashlib.sha256(b).hexdigest()
alpha=2*k*(t-2);beta=(k+7)/t
C={}
for key,F,G in [(10,k+t,1),(20,t-7,k-1),(30,k*k+1,t+1),(6000,t+2,k+5),(6001,k-5,2*t)]:C[key]={16:S.expand(alpha*t*F),64:S.expand((k+7)*F),256:G,4096:S.expand((k+2)*(t+7)*G),65536:key+k*t}
parent=base+'_input.gz';isha=save(parent,matrix(C,3));pairs=struct.pack('<III',0x41533443,25,2)+struct.pack('<QQI',16,64,10)+struct.pack('<QQI',256,4096,20);pairpath=base+'_pairs.bin';Path(pairpath).write_bytes(pairs);psha=hashlib.sha256(pairs).hexdigest()
a=[0]*21;a[0]=1;a[2]=1;b=[0]*21;b[1]=-1;c=[0]*21;c[17]=-1
literal=struct.pack('<IIII',0x41533456,21,0,4)+struct.pack('<II',0,1)+item(0,1,2,a)+struct.pack('<II',1,1)+item(0,k+7,1,b)+struct.pack('<II',2,1)+item(0,1,1,c)+struct.pack('<II',3,1)+item(0,t+7)
lpath=base+'_coefs.gz';lsha=save(lpath,literal)
subprocess.run([prod,parent,pairpath,lpath,base,isha,psha,lsha],check=True);P=json.load(open(base+'_report.json'));osha=P['output_raw_sha256'];tsha=P['trace_raw_sha256'];out=base+'_matrix.bin.gz';trace=base+'_trace.bin.gz'
def run(inp=parent,tr=trace,output=out,ih=isha,th=tsha,oh=osha,mode='verify',label='good',ok=True):
 q=subprocess.run([ver,inp,tr,output,base+'_'+label,ih,th,oh,mode],capture_output=True,text=True);assert(q.returncode==0)==ok,(label,q.stdout,q.stderr);return q
run();O,_,_=decode(out);checks=0
for key,col in C.items():
 assert list(O[key])==[16,256,65536]
 for w,F in col.items():
  if w in [64,4096]:continue
  assert S.cancel(O[key][w]-F)==0;checks+=1
 for A,D,a,b in [(16,64,alpha,beta),(256,4096,1/(k+2),t+7)]:assert S.cancel(a*col[D]-b*col[A])==0;checks+=1
# Independently parse literal trace and check alpha-unit closure, exact row equations and all retained output cells.
raw=gzip.open(trace,'rb').read();at=0;positions=[]
def rd(n):
 global at
 b=raw[at:at+n];assert len(b)==n;at+=n;return b
def u32():return struct.unpack('<I',rd(4))[0]
def u64():return struct.unpack('<Q',rd(8))[0]
def text():return rd(u32()).decode()
def onecol(expected):
 assert u32()==expected and u32()==1 and u64()==0;qp=at+4;q=S.Rational(text());e=struct.unpack('<21q',rd(168));n=u32();N=0;np=[]
 for _ in range(n):ex=u32();length=u32();np.append((at,length));co=int(rd(length));N+=co*k**(ex&255)*t**(ex>>8)
 return q*N*S.prod(f**v for f,v in zip(SF,e)),qp,np
assert(u32(),u32(),u32(),u32())==(0x41533454,25,3,2);assert text()==isha;assert u32()==2
for i in range(2):
 ap=at;A,D=u64(),u64();a,aq,an=onecol(2*i);b,bq,bn=onecol(2*i+1);positions.append((ap,aq,an,bq,bn))
 # Units here are explicitly scalar products of the 21 allowed factors.
 assert S.cancel(a-([alpha,1/(k+2)][i]))==0;checks+=1
 for key,col in C.items():assert S.cancel(a*col.get(D,0)-b*col.get(A,0))==0;checks+=1
keyspos=at;assert[u32()for _ in C]==list(C);assert u32()==0xffffffff;hashpos=at+4;assert text()==osha;assert at==len(raw)
negative=[]
def badtrace(name,b,output=out,oh=osha):
 p=base+'_'+name+'.gz';h=save(p,b);run(tr=p,th=h,output=output,oh=oh,label=name,ok=False);negative.append(name)
b=bytearray(raw);b[positions[0][3]]=ord('2');badtrace('beta_changed_valid_new_SHA',b)
b=bytearray(raw);p,n=positions[0][2][0];assert n==1;b[p]=ord('2');badtrace('alpha_changed_valid_new_SHA',b)
b=bytearray(raw);b[positions[0][0]:positions[0][0]+8]=struct.pack('<Q',4096);badtrace('deleted_anchor_cycle',b)
b=bytearray(raw);b[keyspos:keyspos+4]=struct.pack('<I',6000);badtrace('source_target_role_swapped',b)
# Corrupt only a target deleted coordinate; exact source identities remain true.
T={key:dict(c)for key,c in C.items()};T[6001][64]+=1;p=base+'_bad_target.gz';h=save(p,matrix(T,3));b=bytearray(raw);offset=20;assert b[offset:offset+64].decode()==isha;b[offset:offset+64]=h.encode();p2=base+'_target_relation_omission.gz';hh=save(p2,b);run(inp=p,tr=p2,ih=h,th=hh,label='target_relation_checked',ok=False);negative.append('target_relation_checked_even_when_sources_all_valid')
# Wrong alpha N is not a unit even when trace hash is fresh.
b=bytearray(raw);p,n=positions[0][2][0];expos=p-8;assert struct.unpack('<I',b[expos:expos+4])[0]==0;b[expos:expos+4]=struct.pack('<I',1);badtrace('unknown_alpha_polynomial_forbidden',b)
b=bytearray(gzip.open(out,'rb').read());b[-1]=ord('8')if b[-1]!=ord('8')else ord('9');op=base+'_bad_actual_output.gz';oh=save(op,b);b=bytearray(raw);b[hashpos:hashpos+64]=oh.encode();badtrace('actual_output_and_footer_all_three_new_hashes',b,op,oh)
p=base+'_truncated.gz';Path(p).write_bytes(Path(trace).read_bytes()[:-8]);run(tr=p,label='trailer',ok=False);negative.append('trace_gzip_trailer_required')
run(ih='0'*64,label='wrong_input_SHA',ok=False);negative.append('wrong_input_SHA')
run(mode='restore',label='restore_overwrite_forbidden',ok=False);negative.append('restore_existing_output_forbidden')
# Delete only the verified toy child and restore it from parent+trace, then compare all bytes.
original=Path(out).read_bytes();Path(out).unlink();run(mode='restore',label='restore');assert hashlib.sha256(gzip.open(out,'rb').read()).hexdigest()==osha;assert decode(out)[0]==O
Path('work/7876_unit_row_projection_independent_control_certificate.json').write_text(json.dumps(dict(status='PASS_INDEPENDENT_SYMPY_ROW_PROJECTION_ALL_SOURCES_AND_TARGETS_ALL_RETAINED_CELLS_AND_ACTUAL_DELETE_RESTORE',independent_exact_identities=checks,negative_controls=negative,unknown_alpha_inverse_never_used=True,toy_actual_deleted_output_restored=True),indent=2)+'\n');print('INDEPENDENT_ROW_PROJECTION_CONTROLS_PASS',checks,negative)
