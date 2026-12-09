from pathlib import Path
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/7885_general_row_projection';prod='work/7883_stream_S21_general_unit_row_projection';ver='work/7884_verify_restore_S21_general_unit_row_projection'
C={}
for key,F,G,H in [(10,k+t,1,t),(20,t-7,k-1,k),(30,k*k+1,t+1,k*t),(6000,t+2,k+5,k-1),(6001,k-5,2*t,t-1)]:
 c={16:6*F,256:6*G,65536:6*H};c[64]=-3*(F+2*G+3*H);c[4096]=-2*(4*F-G+2*H);C[key]=c
relations=[(64,{16:1,64:2,256:2,65536:3}),(4096,{16:4,256:-1,4096:3,65536:2})]
def relation_bytes(rels):
 b=struct.pack('<III',0x41533443,26,len(rels))
 for i,(d,c)in enumerate(rels):
  b+=struct.pack('<QII',d,i,len(c))
  for w,a in sorted(c.items()):b+=item(w,1,a)
 return b
parent=base+'_input.gz';isha=save(parent,matrix(C,3));rp=base+'_relations.bin';rr=relation_bytes(relations);Path(rp).write_bytes(rr);rsha=hashlib.sha256(rr).hexdigest();subprocess.run([prod,parent,rp,base,isha,rsha],check=True);P=json.load(open(base+'_report.json'));osha=P['output_raw_sha256'];tsha=P['trace_raw_sha256'];out=base+'_matrix.bin.gz';trace=base+'_trace.bin.gz'
def run(inp=parent,tr=trace,output=out,ih=isha,th=tsha,oh=osha,mode='verify',label='good',ok=True):
 q=subprocess.run([ver,inp,tr,output,base+'_'+label,ih,th,oh,mode],capture_output=True,text=True);assert(q.returncode==0)==ok,(label,q.stdout,q.stderr)
run();O,_,_=decode(out);checks=0
for key,col in C.items():
 for w in [16,256,65536]:assert S.cancel(O[key][w]-col[w])==0;checks+=1
 for d,co in relations:assert S.expand(sum(a*col.get(w,0)for w,a in co.items()))==0;checks+=1
raw=gzip.open(trace,'rb').read();at=0;positions=[]
def rd(n):
 global at
 b=raw[at:at+n];assert len(b)==n;at+=n;return b
def u32():return struct.unpack('<I',rd(4))[0]
def u64():return struct.unpack('<Q',rd(8))[0]
def text():return rd(u32()).decode()
assert(u32(),u32(),u32(),u32())==(0x41533454,26,3,2);assert text()==isha;assert u32()==2
for i,(d,co)in enumerate(relations):
 dp=at;assert u64()==d and u32()==i;lit={};qs={};nps={}
 for _ in range(u32()):
  w=u64();qp=at+4;q=S.Rational(text());ee=struct.unpack('<21q',rd(168));N=0;np=[]
  for _ in range(u32()):ex=u32();length=u32();np.append((at,length));N+=int(rd(length))*k**(ex&255)*t**(ex>>8)
  lit[w]=q*N*S.prod(f**e for f,e in zip(SF,ee));qs[w]=qp;nps[w]=np
 assert lit==co
 for col in C.values():assert S.cancel(sum(a*col.get(w,0)for w,a in lit.items()))==0;checks+=1
 positions.append((dp,qs,nps))
keyspos=at;assert[u32()for _ in C]==list(C);assert u32()==0xffffffff;hashpos=at+4;assert text()==osha;assert at==len(raw)
negative=[]
def badtrace(name,b,output=out,oh=osha):
 p=base+'_'+name+'.gz';h=save(p,b);run(tr=p,th=h,output=output,oh=oh,label=name,ok=False);negative.append(name)
b=bytearray(raw);b[positions[0][1][16]]=ord('2');badtrace('anchor_coefficient_changed_fresh_SHA',b)
b=bytearray(raw);b[positions[0][1][64]]=ord('3');badtrace('drop_coefficient_changed_fresh_SHA',b)
b=bytearray(raw);p,n=positions[0][2][64][0];b[p-8:p-4]=struct.pack('<I',1);badtrace('unknown_polynomial_alpha_cannot_be_inverted',b)
b=bytearray(raw);b[positions[0][0]:positions[0][0]+8]=struct.pack('<Q',4096);badtrace('deleted_reconstruction_anchor',b)
b=bytearray(raw);b[keyspos:keyspos+4]=struct.pack('<I',6000);badtrace('source_target_roles',b)
T={key:dict(c)for key,c in C.items()};T[6001][4096]+=1;p=base+'_bad_target.gz';h=save(p,matrix(T,3));b=bytearray(raw);b[20:84]=h.encode();p2=base+'_target_relation.gz';hh=save(p2,b);run(inp=p,tr=p2,ih=h,th=hh,label='target_relation',ok=False);negative.append('target_only_relation_corruption_checked')
b=bytearray(gzip.open(out,'rb').read());b[-1]=ord('8')if b[-1]!=ord('8')else ord('9');op=base+'_bad_output.gz';oh=save(op,b);b=bytearray(raw);b[hashpos:hashpos+64]=oh.encode();badtrace('actual_output_and_footer_all_three_new_hashes',b,op,oh)
p=base+'_truncated.gz';Path(p).write_bytes(Path(trace).read_bytes()[:-8]);run(tr=p,label='trailer',ok=False);negative.append('gzip_trailer_checked');run(ih='0'*64,label='wrongSHA',ok=False);negative.append('wrong_input_hash');run(mode='restore',label='overwrite',ok=False);negative.append('existing_restore_output_rejected');Path(out).unlink();run(mode='restore',label='actual_deleted_output_restored');assert decode(out)[0]==O and hashlib.sha256(gzip.open(out,'rb').read()).hexdigest()==osha
Path('work/7885_general_unit_row_projection_independent_control_certificate.json').write_text(json.dumps(dict(status='PASS_GENERAL_UNIT_ROW_RELATIONS_ALL_SOURCE_TARGET_SYMPY_FULL_OUTPUT_AND_ACTUAL_DELETE_RESTORE',independent_exact_identities=checks,negative_controls=negative,producer_source_sha256=hashlib.sha256(Path(prod+'.cpp').read_bytes()).hexdigest(),verifier_source_sha256=hashlib.sha256(Path(ver+'.cpp').read_bytes()).hexdigest()),indent=2)+'\n');print('GENERAL_ROW_PROJECTION_INDEPENDENT_CONTROLS_PASS',checks)
