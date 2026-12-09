from pathlib import Path
import json,gzip,struct,hashlib,subprocess,sympy as S
source=Path('work/7792_S21_Gaussian_independent_controls_and_actual.py').read_text();exec(source[:source.index('C={10:')])
parent='/tmp/as4-research/7830_wide_twenty_input.bin.gz';P=json.load(open('work/7830_lookahead_producer_independent_control_certificate.json'));sha=P['twenty_source_frontier_control']['input_raw_sha256'];prefix='/tmp/as4-research/7850b_plain_twenty';producer='work/7846_stream_S21_plain_unit_Gauss';verify='work/7847_replay_unified_stream_S21_unit_Gauss';selector='work/7848_stream_S21_exact_unit_selector'
q=subprocess.run([producer,parent,prefix,'100','16',sha],check=True,capture_output=True,text=True);Path('work/7850_toy_produce.txt').write_text(q.stdout);R=json.load(open(prefix+'_report.json'));assert R['status'].startswith('CANDIDATE_STREAMED_S21_PLAIN_') and R['source_axpy_operations']==0 and R['source_b']is None
A,_,ash=decode(parent);O,_,osh=decode(prefix+'_matrix.bin.gz');traw=gzip.open(prefix+'_trace.bin.gz','rb').read();at=0

def rd(n):
 global at
 b=traw[at:at+n];assert len(b)==n;at+=n;return b
def u32():return struct.unpack('<I',rd(4))[0]
def u64():return struct.unpack('<Q',rd(8))[0]
def txt():return rd(u32()).decode()
def item():
 w=u64();q=S.Rational(txt());e=struct.unpack('<21q',rd(168));N=S.Integer(0);positions=[]
 for _ in range(u32()):
  ex=u32();n=u32();positions.append((at,n));c=int(rd(n));N+=c*k**(ex&255)*t**(ex>>8)
 return w,q*N*S.prod(f**v for f,v in zip(SF,e)),positions
def col():
 key,n=u32(),u32();C={};positions=[]
 for _ in range(n):
  w,v,p=item();assert w not in C;C[w]=v;positions+=p
 return key,C,positions
assert(u32(),u32())==(0x41533454,23);ns,nt=u32(),u32();assert(ns,nt)==(20,2) and txt()==sha;keys=[u32()for _ in range(ns+nt)];assert keys==list(A);assert u32()==1;ka,pr=u32(),u64();assert(ka,pr)==(100,16);key,piv,pivotpositions=col();assert key==ka and set(piv)==set(A[ka]);checks=0
for w,v in piv.items():assert S.cancel(v-A[ka][w])==0;checks+=1
assert u32()==ns+nt-1;firstmu=None
for key in keys:
 if key==ka:continue
 mk,mc,pos=col();assert mk==key and set(mc)<={pr};mu=mc.get(pr,0)
 if firstmu is None and pos:firstmu=pos[0]
 assert S.cancel(mu*piv[pr]-A[key].get(pr,0))==0;checks+=1
 for w in set(A[key])|set(piv)|set(O[key]):assert S.cancel(O[key].get(w,0)-A[key].get(w,0)+mu*piv.get(w,0))==0;checks+=1
assert u32()==2**32-1 and u32()==1 and txt()==osh and u32()==ns-1 and u32()==nt and txt()=='one_plain_known_unit_Gauss' and at==len(traw)
with open('work/7850_toy_verify.txt','w') as f:subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7850_toy_full_replay',sha,R['trace_raw_sha256'],osh,'verify'],check=True,stdout=f,stderr=subprocess.STDOUT)
V=json.load(open('work/7850_toy_full_replay.json'));assert V['source_axpy_operations']==0 and V['actual_source_AXPY_integer_cell_identities']==0 and V['actual_plain_pivot_integer_cell_identities']==len(piv) and V['actual_Gaussian_changed_cell_ZZ_identities']==R['Gaussian_changed_cells_pending_full_ZZ_replay'];neg=[]
for label,(pos,n) in [('actual_literal_pivot',pivotpositions[0]),('literal_Gaussian_multiplier',firstmu)]:
 b=bytearray(traw);digit=pos+n-1;b[digit:digit+1]=b'2' if b[digit:digit+1]!=b'2' else b'3';path=prefix+'_changed_'+label+'.gz';Path(path).write_bytes(gzip.compress(b,mtime=0));q=subprocess.run([verify,parent,path,prefix+'_matrix.bin.gz','work/7850_reject_'+label,sha,hashlib.sha256(b).hexdigest(),osh,'verify'],capture_output=True,text=True);assert q.returncode and ('integer identity' in q.stderr or 'multiplier times' in q.stderr or 'not knownunit' in q.stderr);neg.append(label+'_correct_new_trace_SHA')
b=bytearray(gzip.open(prefix+'_matrix.bin.gz','rb').read());pos=16+8+8;n=struct.unpack_from('<I',b,pos)[0];pos+=4+n+168;assert struct.unpack_from('<I',b,pos)[0];pos+=4+4;n=struct.unpack_from('<I',b,pos)[0];pos+=4;b[pos+n-1:pos+n]=b'2' if b[pos+n-1:pos+n]!=b'2' else b'3';badsha=hashlib.sha256(b).hexdigest();badout=prefix+'_changed_output.gz';Path(badout).write_bytes(gzip.compress(b,mtime=0));bt=bytearray(traw);pos=bt.rfind(osh.encode());assert pos>=0;bt[pos:pos+64]=badsha.encode();badtrace=prefix+'_changed_footer_trace.gz';Path(badtrace).write_bytes(gzip.compress(bt,mtime=0));q=subprocess.run([verify,parent,badtrace,badout,'work/7850_reject_changed_output',sha,hashlib.sha256(bt).hexdigest(),badsha,'verify'],capture_output=True,text=True);assert q.returncode and 'output coefficient differs' in q.stderr;neg.append('actual_output_and_trace_footer_all3_correct_new_SHA')
path=prefix+'_truncated_trace.gz';Path(path).write_bytes(Path(prefix+'_trace.bin.gz').read_bytes()[:-8]);q=subprocess.run([verify,parent,path,prefix+'_matrix.bin.gz','work/7850_reject_truncated_trace',sha,R['trace_raw_sha256'],osh,'verify'],capture_output=True,text=True);assert q.returncode;neg.append('trace_gzip_trailer_truncation')
q=subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7850_restore_requires_fresh',sha,R['trace_raw_sha256'],osh,'restore'],capture_output=True,text=True);assert q.returncode and 'fresh' in q.stderr;neg.append('restore_refuses_existing_output')
Path(prefix+'_matrix.bin.gz').unlink()
with open('work/7850_toy_restore.txt','w') as f:subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7850_toy_literal_restore',sha,R['trace_raw_sha256'],osh,'restore'],check=True,stdout=f,stderr=subprocess.STDOUT)
Rest=json.load(open('work/7850_toy_literal_restore.json'));assert Rest['output_raw_sha256']==osh and Rest['output_cells_restored_without_old_output']==R['output_cells']
q=subprocess.run([producer,parent,prefix+'_target_role','6000','16',sha],capture_output=True,text=True);assert q.returncode and 'target used as source' in q.stderr;neg.append('target_cannot_be_source_pivot')
# Backward compatibility with the already tested combined trace22.
old='/tmp/as4-research/7841b_compound_twenty';Q=json.load(open(old+'_report.json'))
with open('work/7850_backward_compound22_verify.txt','w') as f:subprocess.run([verify,parent,old+'_trace.bin.gz',old+'_matrix.bin.gz','work/7850_backward_compound22_replay',sha,Q['trace_raw_sha256'],Q['output_raw_sha256'],'verify'],check=True,stdout=f,stderr=subprocess.STDOUT)
B=json.load(open('work/7850_backward_compound22_replay.json'));assert B['source_axpy_operations']==1 and B['actual_Gaussian_changed_cell_ZZ_identities']==Q['Gaussian_changed_cells_pending_full_ZZ_replay']
# Independent metadata selector check: all20 source-unit candidates tie at252;
# target unit cells are deliberately excluded from the candidate set.
subprocess.run([selector,parent,'work/7850_toy_unit_selection.json',sha],check=True,stdout=subprocess.DEVNULL);M=json.load(open('work/7850_toy_unit_selection.json'));assert(M['selected_source_key'],M['selected_word'],M['selection_score'],M['known_unit_source_cells'])==(100,16,252,20)
q=subprocess.run([selector,parent,'/tmp/as4-research/7850_wrong_selector_SHA.json','0'*64],capture_output=True,text=True);assert q.returncode;neg.append('selector_wrong_full_RAW_SHA')
record={'status':'PASS_STREAMED_PLAIN_GAUSS_SYMPY_FULL_OUTPUT_REPLAY_ACTUAL_RESTORE_AND_COMPOUND22_COMPATIBILITY','producer_source_sha256':hashlib.sha256(Path(producer+'.cpp').read_bytes()).hexdigest(),'verifier_source_sha256':hashlib.sha256(Path(verify+'.cpp').read_bytes()).hexdigest(),'selector_source_sha256':hashlib.sha256(Path(selector+'.cpp').read_bytes()).hexdigest(),'independent_Sympy_identities':checks,'plain_full_replay':V,'plain_actual_restore':Rest,'backward_combined_trace22_replay':B,'independent_selector_expected_tie_and_source_only_roles':True,'negative_controls':neg,'scope':'Small independent controls. Every actual PL step still requires whole actual output comparison and full RAW restoration before chain promotion.'};Path('work/7850_plain_stream_Gauss_control_certificate.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],checks)
