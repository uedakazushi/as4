from pathlib import Path
import json,struct,gzip,hashlib,subprocess,re
source=Path('work/7792_S21_Gaussian_independent_controls_and_actual.py').read_text();exec(source[:source.index('C={10:')])
source=Path('work/7797_S21_batch_independent_controls_and_actual.py').read_text();exec(source[source.index('def replay('):source.index('steps,checks,position,traw=replay(')])
raw=bytearray(struct.pack('<IIII',0x41533456,21,20,2))
def item(word,q,e,N):
 global raw
 raw+=struct.pack('<Q',word);b=str(q).encode();raw+=struct.pack('<I',len(b))+b+struct.pack('<21q',*e);terms=S.Poly(N,k,t,domain='ZZ').terms();raw+=struct.pack('<I',len(terms))
 for (a,b),c in terms:
  txt=str(c).encode();raw+=struct.pack('<II',a|(b<<8),len(txt))+txt
for j in range(20):
 raw+=struct.pack('<II',100+j,3);e=[0]*21;item(16,S.Rational(1,j+1),e,1);e=[0]*21;e[1]=1;item(256,1,e,k+j+7);e=[0]*21;e[0]=1;item(4096,1,e,t+j+7)
for key,coeff in [(6000,[7,k+11,t+13]),(6001,[5,k*t+17,k+t+19])]:
 raw+=struct.pack('<II',key,3)
 for word,N in zip([16,256,4096],coeff):
  if S.sympify(N).is_number:item(word,N,[0]*21,1)
  else:item(word,1,[0]*21,N)
parent='/tmp/as4-research/7830_wide_twenty_input.bin.gz';Path(parent).write_bytes(gzip.compress(raw,mtime=0));sha=hashlib.sha256(raw).hexdigest();prefix='/tmp/as4-research/7830_wide_twenty';q=subprocess.run(['work/7829_two_stage_lookahead_candidate_S21_batch_Gaussian',parent,prefix,sha,'1','180'],check=True,capture_output=True,text=True);Path('work/7830_wide_twenty_produce.txt').write_text(q.stdout);assert 'S21_COARSE_LOOKAHEAD_SOURCE_CANDIDATES 20' in q.stdout and 'S21_LOOKAHEAD_SELECTED candidates 12' in q.stdout
R=json.load(open(prefix+'_report.json'));assert R['completed_steps']==1 and R['literal_steps'][0]['pivot_source_key']in range(100,120)
A,_,ash=decode(parent);O,_,osh=decode(prefix+'_matrix.bin.gz');steps,checks,pos,traw=replay(prefix+'_trace.bin.gz',A,ash,O,osh);assert steps==1
q=subprocess.run(['work/7798_S21_literal_batch_trace_replay',parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7830_twenty_source_literal_replay',ash,R['trace_raw_sha256'],osh],check=True,capture_output=True,text=True);V=json.load(open('work/7830_twenty_source_literal_replay.json'));assert V['status'].startswith('PASS_INDEPENDENT_LITERAL_')
p=Path('work/7830_lookahead_producer_independent_control_certificate.json');d=json.loads(p.read_text());d['twenty_source_frontier_control']={'candidates_considered':20,'independent_Sympy_checks':checks,'actual_source_pivot_not_target':True,'full_literal_replay':V,'input_raw_sha256':ash,'output_raw_sha256':osh};p.write_text(json.dumps(d,indent=2)+'\n');print('PASS_TWENTY_DISTINCT_SOURCE_FRONTIER_AND_ALL_CELLS_SYMPY_LITERAL_REPLAY',checks)
