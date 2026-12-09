from pathlib import Path
import json,struct,gzip,hashlib,subprocess,sympy as S,copy
source=Path('work/7792_S21_Gaussian_independent_controls_and_actual.py').read_text();exec(source[:source.index('C={10:')])
parent='/tmp/as4-research/7830_wide_twenty_input.bin.gz';P=json.load(open('work/7830_lookahead_producer_independent_control_certificate.json'));sha=P['twenty_source_frontier_control']['input_raw_sha256'];prefix='/tmp/as4-research/7841b_compound_twenty';producer='work/7839_stream_S21_source_AXPY_unit_Gauss';verify='work/7840_replay_stream_S21_source_AXPY_unit_Gauss'
raw=bytearray(struct.pack('<IIIIIIQ',0x41533456,21,0,1,0,1,0));raw+=struct.pack('<I',1)+b'1'+struct.pack('<21q',*([0]*21))+struct.pack('<III',1,0,1)+b'1';lamfile='/tmp/as4-research/7841_unit_lambda.bin.gz';Path(lamfile).write_bytes(gzip.compress(raw,mtime=0));lsha=hashlib.sha256(raw).hexdigest();q=subprocess.run([producer,parent,lamfile,prefix,sha,lsha,'100','101','256'],check=True,capture_output=True,text=True);Path('work/7841_toy_produce.txt').write_text(q.stdout);R=json.load(open(prefix+'_report.json'));assert R['status'].startswith('CANDIDATE_') and R['completed_steps']==1 and R['source_axpy_operations']==1 and R['output_source_count']==19
A,_,ash=decode(parent);O,_,osh=decode(prefix+'_matrix.bin.gz');traw=gzip.open(prefix+'_trace.bin.gz','rb').read();at=0;first_axpy_position=None;first_mu_position=None

def rd(n):
 global at
 b=traw[at:at+n];assert len(b)==n;at+=n;return b
def u32():return struct.unpack('<I',rd(4))[0]
def u64():return struct.unpack('<Q',rd(8))[0]
def txt():return rd(u32()).decode()
def item():
 w=u64();qpos=at+4;qs=txt();powers=struct.unpack('<21q',rd(168));N=S.Integer(0);pos=None
 for _ in range(u32()):
  ex=u32();n=u32();p=at;co=int(rd(n));N+=co*k**(ex&255)*t**(ex>>8)
  if pos is None:pos=(p,n)
 return w,S.Rational(qs)*N*S.prod(f**e for f,e in zip(SF,powers)),(qpos,len(qs)),pos
def col():
 key=u32();n=u32();out={};positions=[]
 for _ in range(n):
  w,v,qpos,npos=item();assert w not in out;out[w]=v;positions.append(npos)
 return key,out,positions
assert(u32(),u32())==(0x41533454,22);ns,nt=u32(),u32();assert(ns,nt)==(20,2) and txt()==sha;keys=[u32()for _ in range(ns+nt)];assert keys==list(A);assert u32()==2;ka,kb,pr=u32(),u32(),u64();assert(ka,kb,pr)==(100,101,256);w,lam,first_axpy_position,_=item();assert w==0 and lam==1;key,piv,_=col();assert key==ka;checks=0
for w in set(A[ka])|set(A[kb])|set(piv):assert S.cancel(piv.get(w,0)-A[ka].get(w,0)+lam*A[kb].get(w,0))==0;checks+=1
assert S.cancel(piv[pr]+t)==0;assert u32()==ns+nt-1
for key in keys:
 if key==ka:continue
 muKey,C,positions=col();assert muKey==key and len(C)<=1 and set(C)<={pr};mu=C.get(pr,0)
 if positions and first_mu_position is None:first_mu_position=positions[0]
 assert S.cancel(mu*piv[pr]-A[key].get(pr,0))==0;checks+=1
 for w in set(A[key])|set(piv)|set(O[key]):assert S.cancel(O[key].get(w,0)-A[key].get(w,0)+mu*piv.get(w,0))==0;checks+=1
assert u32()==2**32-1 and u32()==1 and txt()==osh and u32()==ns-1 and u32()==nt;assert txt()=='one_source_axpy_plus_one_known_unit_Gauss' and at==len(traw)
with open('work/7841_toy_verify.txt','w') as f:subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7841_toy_full_replay',sha,R['trace_raw_sha256'],osh,'verify'],check=True,stdout=f,stderr=subprocess.STDOUT)
V=json.load(open('work/7841_toy_full_replay.json'));assert V['actual_Gaussian_changed_cell_ZZ_identities']==R['Gaussian_changed_cells_pending_full_ZZ_replay']
negatives=[]
for name,pos in [('axpy_lambda',first_axpy_position),('Gaussian_multiplier',first_mu_position)]:
 p,n=pos;bad=bytearray(traw);digit=p+n-1;bad[digit:digit+1]=b'2' if bad[digit:digit+1]!=b'2' else b'3';bp=prefix+'_modified_'+name+'.gz';Path(bp).write_bytes(gzip.compress(bad,mtime=0));q=subprocess.run([verify,parent,bp,prefix+'_matrix.bin.gz','work/7841_reject_'+name,sha,hashlib.sha256(bad).hexdigest(),osh,'verify'],capture_output=True,text=True);assert q.returncode and ('integer identity' in q.stderr or 'multiplier times' in q.stderr);negatives.append(name+'_correct_new_trace_SHA')
# Forge an actual output coefficient and its trace footer, with correct new hashes.
bad=bytearray(gzip.open(prefix+'_matrix.bin.gz','rb').read());pos=16+8+8;n=struct.unpack_from('<I',bad,pos)[0];pos+=4+n+168;nn=struct.unpack_from('<I',bad,pos)[0];assert nn;pos+=4+4;n=struct.unpack_from('<I',bad,pos)[0];pos+=4;bad[pos+n-1:pos+n]=b'2' if bad[pos+n-1:pos+n]!=b'2' else b'3';badout=prefix+'_modified_output.gz';Path(badout).write_bytes(gzip.compress(bad,mtime=0));badsha=hashlib.sha256(bad).hexdigest();badtr=bytearray(traw);pos=badtr.rfind(osh.encode());assert pos>=0;badtr[pos:pos+64]=badsha.encode();bt=prefix+'_modified_output_footer_trace.gz';Path(bt).write_bytes(gzip.compress(badtr,mtime=0));q=subprocess.run([verify,parent,bt,badout,'work/7841_reject_modified_output',sha,hashlib.sha256(badtr).hexdigest(),badsha,'verify'],capture_output=True,text=True);assert q.returncode and 'output coefficient differs' in q.stderr;negatives.append('actual_output_and_trace_footer_all_correct_new_SHA')
q=subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7841_restore_requires_fresh',sha,R['trace_raw_sha256'],osh,'restore'],capture_output=True,text=True);assert q.returncode and 'fresh' in q.stderr;negatives.append('restore_refuses_existing_output')
# Actual restoration after deletion of only the fully verified toy output.
Path(prefix+'_matrix.bin.gz').unlink()
with open('work/7841_toy_restore.txt','w') as f:subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7841_toy_literal_restore',sha,R['trace_raw_sha256'],osh,'restore'],check=True,stdout=f,stderr=subprocess.STDOUT)
Rest=json.load(open('work/7841_toy_literal_restore.json'));assert Rest['output_raw_sha256']==osh and Rest['output_cells_restored_without_old_output']==R['output_cells']
q=subprocess.run([producer,parent,lamfile,prefix+'_target_role',sha,lsha,'6000','101','256'],capture_output=True,text=True);assert q.returncode and 'target used as source' in q.stderr;negatives.append('target_cannot_be_source_A')
q=subprocess.run([producer,parent,lamfile,prefix+'_wrongSHA','0'*64,lsha,'100','101','256'],capture_output=True,text=True);assert q.returncode and 'INPUT_RAW_SHA' in q.stderr;negatives.append('wrong_actual_input_RAW_SHA')
report={'status':'PASS_STREAMED_COMPOUND_SOURCE_AXPY_UNIT_GAUSS_INDEPENDENT_SYMPY_FULL_REPLAY_AND_ACTUAL_RESTORATION','producer_source_sha256':hashlib.sha256(Path('work/7839_stream_S21_source_AXPY_unit_Gauss.cpp').read_bytes()).hexdigest(),'verifier_source_sha256':hashlib.sha256(Path('work/7840_replay_stream_S21_source_AXPY_unit_Gauss.cpp').read_bytes()).hexdigest(),'independent_Sympy_identities':checks,'toy_full_replay':V,'toy_actual_literal_restore':Rest,'negative_controls':negatives,'scope':'Small independent example only. Every actual original PL compound step still needs full literal replay and actual complete RAW restoration before promotion.'};Path('work/7841_compound_source_AXPY_Gauss_control_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],checks)
