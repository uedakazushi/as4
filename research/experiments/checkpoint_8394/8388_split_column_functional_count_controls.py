from pathlib import Path
import struct,json,hashlib,gzip,os,subprocess,sympy as S,time
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
start=time.monotonic();cases=[];negative=[]
def canonical_item(word,F):
 P=S.Poly(S.cancel(F),k,t,domain='QQ');q,N=P.primitive();e=[0]*21
 if N.LC()<0:q=-q;N=-N
 for j,f in enumerate(SF):
  p=S.Poly(f,k,t,domain='QQ')
  while True:
   Q,R=N.div(p)
   if not R.is_zero:break
   N=Q;e[j]+=1
 content,N=N.primitive();q*=content
 return item(word,N.as_expr(),q,e),len(N.terms())
def canonical_matrix(C,ns):
 out=struct.pack('<IIII',0x41533456,21,ns,len(C)-ns);nn=0;rows=set()
 for key,col in C.items():
  col={w:S.cancel(F)for w,F in col.items()if S.cancel(F)!=0};out+=struct.pack('<II',key,len(col))
  for w,F in sorted(col.items()):
   b,n=canonical_item(w,F);out+=b;nn+=n;rows.add(w)
 return out,nn,rows
for case,scale in [('unit_one',S.Integer(1)),('known_unit_k',k)]:
 stem='work/8388_'+case;a=2*t+3;b=5*t+7;h=k+1;D={16:scale*(5+b*h),64:scale*(-2-a*h),256:scale*(k*t+7)};B={16:k+t+1,64:k*k+2*t+3,256:k*k*t+11};C={16:k*k+t*t+5,64:k*t+13,256:k+t+17};lam=k+t
 assert S.expand(a*D[16]+b*D[64])==scale
 cols={10:{w:S.expand(D[w]+lam*B[w])for w in D},20:B,30:C,6000:{w:S.expand(3*D[w]+k*B[w]+t*C[w])for w in D}}
 raw,nn,rows=canonical_matrix(cols,3);parent=stem+'_input.gz';ih=save(parent,raw);sr=struct.pack('<IIIIII',0x41533456,21,0,1,20,1)+item(0,lam);sf=stem+'_donors.gz';sh=save(sf,sr);fr=struct.pack('<IIII',0x41533456,21,0,2)+struct.pack('<II',0,1)+item(16,a)+struct.pack('<II',1,1)+item(64,b);ff=stem+'_functional.gz';fh=save(ff,fr)
 def run(label,ih0=ih,fh0=fh,ff0=ff,ka=10,okay=True):
  fd=os.memfd_create('as4_functional_count_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
  args=['work/8387_native',parent,sf,ff0,stem+'_'+label,ih0,sh,fh0,str(ka),f'/proc/self/fd/{fd}'];r=subprocess.run(args,pass_fds=[fd],capture_output=True,text=True,timeout=60);assert(r.returncode==0)==okay,(args,r.stdout,r.stderr);assert os.fstat(fd).st_size==0;os.close(fd)
 run('good');r=json.load(open(stem+'_good_report.json'));expected={}
 for key,col in cols.items():
  if key==10:continue
  mu=S.cancel((a*col.get(16,0)+b*col.get(64,0))/scale);expected[key]={w:S.cancel(col.get(w,0)-mu*D.get(w,0))for w in rows}
  assert S.cancel(a*expected[key][16]+b*expected[key][64])==0
 eraw,enn,ers=canonical_matrix(expected,2);assert r['output_NN']==enn and r['output_RAW_bytes']==len(eraw)and r['output_raw_sha256']==hashlib.sha256(eraw).hexdigest()and r['output_rows']==len(ers);assert r['all_original_coordinates_retained']and r['matrix_output_bytes']==0
 run('wrong_input',ih0='0'*64,okay=False);negative.append(case+'_whole_input_SHA')
 run('wrong_functional_hash',fh0='0'*64,okay=False);negative.append(case+'_whole_functional_SHA')
 run('target_as_source',ka=6000,okay=False);negative.append(case+'_target_as_source')
 bad=struct.pack('<IIII',0x41533456,21,0,1)+struct.pack('<II',0,1)+item(16,k+7);bf=stem+'_unknown_unit_functional.gz';bh=save(bf,bad);run('unknown_unit',ff0=bf,fh0=bh,okay=False);negative.append(case+'_unknown_polynomial_inverse_forbidden')
 bad=struct.pack('<IIII',0x41533456,21,0,2)+struct.pack('<II',0,1)+item(16,a)+struct.pack('<II',1,1)+item(16,b);bf=stem+'_duplicate_functional_row.gz';bh=save(bf,bad);run('duplicate_row',ff0=bf,fh0=bh,okay=False);negative.append(case+'_duplicate_functional_row')
 cases.append(dict(case=case,all_sources_targets_independent_Sympy=True,canonical_RAW_NN_rows_SHA_exact=True,source_reconstructed_from_actual_two_columns=True,functional_coefficients_both_nonunits=True,count_matrix_output_bytes=0))
Path('work/8388_functional_count_independent_certificate.json').write_text(json.dumps(dict(status='PASS_SPLIT_COLUMN_FUNCTIONAL_COUNT_ALL_SOURCES_TARGETS_CANONICAL_RAW_NN_SHA_INDEPENDENT_SYMPY_AND_NEGATIVE_GUARDS',cases=cases,negative_controls=negative,actual_large_matrix_operation_applied=False,seconds=time.monotonic()-start),indent=2)+'\n');print('FUNCTIONAL_COUNT_ALL_INDEPENDENT_CONTROLS_PASS',len(cases),len(negative),flush=True)
