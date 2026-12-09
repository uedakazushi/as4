from pathlib import Path
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/7909_multi_source_60M';prod='work/7908_stream_S21_multi_source_AXPY_unit_Gauss_60M';ver='work/7898_replay_restore_S21_multi_source_AXPY_unit_Gauss'
lam={20:k+7,30:t-2};pr=16;P={16:2*(k+2),256:k+7,4096:t+7};C={20:{16:k*t+1,256:t-7,4096:k*t},30:{16:k*k+t,256:k-7,4096:t*t+1}}
C[10]={w:S.expand(P.get(w,0)+sum(a*C[key].get(w,0)for key,a in lam.items()))for w in[16,256,4096]};C={10:C[10],20:C[20],30:C[30],40:{16:k+t+7,256:k*t-7,4096:2},50:{256:k+1},60:{},70:{16:t*t+1,4096:k+5},6000:{16:k*t+3,256:t+1,4096:k-1},6001:{16:t-7,256:k*k+1,4096:k*t+7}}
parent=base+'_input.gz';isha=save(parent,matrix(C,7));lit=struct.pack('<IIII',0x41533456,21,0,2)+struct.pack('<II',20,1)+item(0,k+7)+struct.pack('<II',30,1)+item(0,t-2);scalar=base+'_donors.gz';lsha=save(scalar,lit);subprocess.run([prod,parent,scalar,base,isha,lsha,'10','16'],check=True);R=json.load(open(base+'_report.json'));out=base+'_matrix.bin.gz';trace=base+'_trace.bin.gz';osha=R['output_raw_sha256'];tsha=R['trace_raw_sha256'];assert R['source_axpy_operations']==2 and R['output_source_count']==6
A,_,_=decode(parent);O,_,_=decode(out);raw=gzip.open(trace,'rb').read();at=0

def rd(n):
 global at
 b=raw[at:at+n];assert len(b)==n;at+=n;return b
def u32():return struct.unpack('<I',rd(4))[0]
def u64():return struct.unpack('<Q',rd(8))[0]
def readtxt():return rd(u32()).decode()
def it():
 w=u64();qp=at+4;qs=readtxt();ee=struct.unpack('<21q',rd(168));N=0;np=[]
 for _ in range(u32()):ex=u32();n=u32();np.append((at,n));N+=int(rd(n))*k**(ex&255)*t**(ex>>8)
 return w,S.Rational(qs)*N*S.prod(f**e for f,e in zip(SF,ee)),(qp,len(qs)),np
def col():
 key,n=u32(),u32();c={};pos={}
 for _ in range(n):
  w,v,qp,np=it();assert w not in c;c[w]=v;pos[w]=(qp,np)
 return key,c,pos
assert(u32(),u32(),u32(),u32())==(0x41533454,27,7,2)and readtxt()==isha;keys=[u32()for _ in C];assert keys==list(C);assert u32()==3;apos=at;assert u32()==10 and u64()==16;ndpos=at;assert u32()==2;donorpos=[];lpos=[]
for key in lam:
 donorpos.append(at);assert u32()==key;w,v,qp,np=it();assert w==0 and S.cancel(v-lam[key])==0;lpos.append((qp,np))
key,pivot,pivpos=col();assert key==10;checks=0
for w in set(A[10])|set(pivot)|set(A[20])|set(A[30]):assert S.cancel(pivot.get(w,0)-A[10].get(w,0)+sum(lam[key]*A[key].get(w,0)for key in lam))==0;checks+=1
assert S.cancel(pivot[16]-2*(k+2))==0 and u32()==8;mupos=[]
for key in keys:
 if key==10:continue
 mk,mc,pos=col();assert mk==key and set(mc)<={16};mu=mc.get(16,0)
 if pos:mupos.append(pos[16])
 assert S.cancel(mu*pivot[16]-A[key].get(16,0))==0;checks+=1
 for w in set(A[key])|set(pivot)|set(O[key]):assert S.cancel(O[key].get(w,0)-A[key].get(w,0)+mu*pivot.get(w,0))==0;checks+=1
assert u32()==0xffffffff and u32()==1;hashpos=at+4;assert readtxt()==osha and u32()==6 and u32()==2 and readtxt()=='multi_source_axpy_plus_one_known_unit_Gauss' and at==len(raw)
def run(tr=trace,output=out,ih=isha,th=tsha,oh=osha,mode='verify',name='good',ok=True):
 q=subprocess.run([ver,parent,tr,output,base+'_'+name,ih,th,oh,mode],capture_output=True,text=True);assert(q.returncode==0)==ok,(name,q.stdout,q.stderr)
run();neg=[]
def bad(name,b,output=out,oh=osha):
 path=base+'_'+name+'.gz';sha=save(path,b);run(tr=path,th=sha,output=output,oh=oh,name=name,ok=False);neg.append(name)
for j,(qp,np)in enumerate(lpos):
 b=bytearray(raw);p,n=np[0];b[p+n-1]=ord('8')if b[p+n-1]!=ord('8')else ord('9');bad('donor'+str(j)+'_coefficient_new_SHA',b)
b=bytearray(raw);qp,np=mupos[0];p,n=np[0];b[p+n-1]=ord('8')if b[p+n-1]!=ord('8')else ord('9');bad('Gaussian_multiplier_new_SHA',b)
b=bytearray(raw);qp,np=pivpos[256];p,n=np[0];b[p+n-1]=ord('8')if b[p+n-1]!=ord('8')else ord('9');bad('nonpivot_constructed_source_coefficient_new_SHA',b)
b=bytearray(raw);b[donorpos[1]:donorpos[1]+4]=struct.pack('<I',20);bad('duplicate_donor',b)
b=bytearray(raw);b[donorpos[1]:donorpos[1]+4]=struct.pack('<I',6000);bad('target_used_as_donor',b)
b=bytearray(raw);b[donorpos[0]:donorpos[0]+4]=struct.pack('<I',10);bad('source_A_reused_as_donor',b)
b=bytearray(raw);b[ndpos:ndpos+4]=struct.pack('<I',65);bad('unbounded_donor_count',b)
b=bytearray(gzip.open(out,'rb').read());b[-1]=ord('8')if b[-1]!=ord('8')else ord('9');op=base+'_bad_output.gz';oh=save(op,b);b=bytearray(raw);b[hashpos:hashpos+64]=oh.encode();bad('actual_output_and_footer_all_three_new_hashes',b,op,oh)
p=base+'_truncated.gz';Path(p).write_bytes(Path(trace).read_bytes()[:-8]);run(tr=p,name='trailer',ok=False);neg.append('strict_gzip_trailer');run(ih='0'*64,name='wrong_input_SHA',ok=False);neg.append('wrong_input_SHA');run(mode='restore',name='existing_output_restore',ok=False);neg.append('existing_output_restore');Path(out).unlink();run(mode='restore',name='actual_deleted_child_restored');assert decode(out)[0]==O and hashlib.sha256(gzip.open(out,'rb').read()).hexdigest()==osha
# A donor role error must also be rejected by the producer itself.
b=bytearray(lit);offset=16;assert struct.unpack_from('<I',b,offset)[0]==20;b[offset:offset+4]=struct.pack('<I',6000);p=base+'_bad_target_donor_input.gz';h=save(p,b);q=subprocess.run([prod,parent,p,base+'_bad_target_donor_producer',isha,h,'10','16'],capture_output=True,text=True);assert q.returncode;neg.append('producer_target_donor_rejected')
additional=[]
for weights in [{20:k+7},{20:k+7,30:t-2,40:t+7}]:
 count=len(weights);cc={key:dict(col)for key,col in C.items()};cc[10]={w:S.expand(P.get(w,0)+sum(v*cc[key].get(w,0)for key,v in weights.items()))for w in[16,256,4096]};inp=base+'_extra'+str(count)+'_input.gz';ih=save(inp,matrix(cc,7));sc=struct.pack('<IIII',0x41533456,21,0,count)
 for key,v in weights.items():sc+=struct.pack('<II',key,1)+item(0,v)
 scalar2=base+'_extra'+str(count)+'_scalars.gz';sh=save(scalar2,sc);prefix=base+'_extra'+str(count);subprocess.run([prod,inp,scalar2,prefix,ih,sh,'10','16'],check=True,stdout=subprocess.DEVNULL);rr=json.load(open(prefix+'_report.json'));subprocess.run([ver,inp,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz',prefix+'_verify',ih,rr['trace_raw_sha256'],rr['output_raw_sha256'],'verify'],check=True,stdout=subprocess.DEVNULL);assert rr['source_axpy_operations']==count and decode(prefix+'_matrix.bin.gz')[0]==O
 for w in[16,256,4096]:assert S.cancel(cc[10].get(w,0)-sum(v*cc[key].get(w,0)for key,v in weights.items())-P.get(w,0))==0;checks+=1
 additional.append(count)
Path('work/7909_multi_source_AXPY_Gauss_60M_independent_control_certificate.json').write_text(json.dumps(dict(status='PASS_MULTI_SOURCE_AXPY_UNIT_GAUSS_ALL_SYMPY_IDENTITIES_OUTPUT_AND_ACTUAL_DELETE_RESTORE',independent_exact_identities=checks,source_AXPY_operations=2,arbitrary_polynomial_R_donor_coefficient_exercised=True,known_unit_pivot_required=True,additional_independently_verified_donor_counts=additional,negative_controls=neg,producer_source_sha256=hashlib.sha256(Path(prod+'.cpp').read_bytes()).hexdigest(),verifier_source_sha256=hashlib.sha256(Path(ver+'.cpp').read_bytes()).hexdigest()),indent=2)+'\n');print('MULTI_SOURCE_AXPY_GAUSS_INDEPENDENT_PASS',checks,neg)
