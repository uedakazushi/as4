from pathlib import Path
import sympy as S,json,struct,hashlib,subprocess,runpy
k,t=S.symbols('k tau');SF=[t,t-2,t-4,k*k-k*t+2*k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6];B=[{16:SF[3]*t*(k+t),256:SF[3]*t*(k-5)},{16:(t-2)**2*(k-5),256:(t-2)**2*(t+3)},{16:k-5,256:(k-5)*(t+1)},{16:(t-4)*SF[4],256:(t-4)*SF[5]},{16:SF[3]*SF[4],256:SF[3]*SF[5]},{16:2*t*t*SF[5],256:4*t*t*SF[5]*(k-5)}];keys=[1,2,3,6000,6001,6002];raw=bytearray(struct.pack('<IIII',0x4153344B,0,3,3))
for key,C in zip(keys,B):
 raw+=struct.pack('<II',key,len(C))
 for w,F in C.items():
  terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',w,len(terms))
  for(a,b),n in terms:
   s=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(s))+s
prefix='/tmp/as4-research/7722_original_PL_GF_control';parent=prefix+'_original_AS4K.bin';Path(parent).write_bytes(raw);sha=hashlib.sha256(raw).hexdigest();rows='work/7722_control_words.txt';Path(rows).write_text('2\n16\n256\n');args=['work/7721_export_original_PL_root_fixed_kappa5_GF',parent,'1009',rows,prefix,sha];q=subprocess.run(args,capture_output=True,text=True);assert q.returncode==0,q.stderr;A=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix'](prefix+'_matrix.bin.gz');checks=0
for col,C in zip(A['columns'],B):
 vals=[S.Poly(C.get(w,0).subs(k,5)if hasattr(C.get(w,0),'subs')else C.get(w,0),t,domain='QQ')for w in[16,256]];G=S.Poly(0,t,domain='QQ')
 for F in vals:G=S.gcd(G,F)
 ex=[]
 for F in SF:
  f=S.Poly(F.subs(k,5),t,domain='QQ');n=0
  while G:
   g,r=S.div(G,f)
   if r:break
   G=g;n+=1
  ex.append(-n)
 assert col['known_unit_scale_exponents']==ex
 for j,F in enumerate(vals):
  expected=S.Poly(S.cancel(F.as_expr()*S.prod(f.subs(k,5)**e for f,e in zip(SF,ex))),t,domain='QQ');values=[]
  for i in range(expected.degree()+1 if expected else 0):
   c=expected.nth(i);values.append(int(c.p)%1009*pow(int(c.q)%1009,-1,1009)%1009)
  assert col['polynomial_coefficients'][j]==values;checks+=1
assert not any(A['columns'][2]['polynomial_coefficients']);assert max(map(len,A['columns'][0]['polynomial_coefficients']))==2;negative=[]
for name,idx,value in [('wrong_RAW_SHA',5,'0'*64),('composite_prime',2,'1000')]:
 a=args.copy();a[idx]=value;a[4]=prefix+'_'+name;q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append(name)
path=prefix+'_truncated.bin';Path(path).write_bytes(raw[:-1]);a=args.copy();a[1]=path;a[4]=prefix+'_truncated';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('truncated_original_raw')
report=dict(status='PASS_ORIGINAL_PL_AS4K_FIXED_GF_EXPORT_INDEPENDENT_SYMPY_UNIT_CONTENT_AND_ZERO_COLUMNS',independent_polynomial_cells=checks,unknown_common_polynomial_factors_retained=True,specialized_zero_source_retained=True,negative_controls=negative,scope='Small exact original integer-polynomial fixture only. Actual original PL root export and characteristic-zero necessity remain separate.');Path('work/7722_original_PL_root_GF_control_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
R=json.load(open('work/6702_fresh_global_original_L_residual_binding.json'));G=json.load(open('work/6320_two_parameter_module_gf_input.json'));assert G['raw_source_sha256']==R['PL_residual_binary_sha256'];words='work/7722_original_PL_516_words.txt';Path(words).write_text(str(len(G['rows']))+'\n'+'\n'.join(map(str,G['rows']))+'\n');prefix='/tmp/as4-research/7722_actual_original_PL_root_fixed5_GF'
with open('work/7722_actual_original_PL_GF_export.txt','w')as f:subprocess.run(['work/7721_export_original_PL_root_fixed_kappa5_GF','work/6319_three_L_residual_source.bin','1000000007',words,prefix,R['PL_residual_binary_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True)
N=json.load(open(prefix+'_report.json'));assert N['input_raw_bytes']==R['PL_residual_bytes'];Path('work/7722_actual_original_PL_fixed_GF_export_report.json').write_text(json.dumps(N,indent=2)+'\n');print('ACTUAL_ORIGINAL_PL_ROOT_GF',N['maximum_tau_degree'],N['target_degrees'],N['known_column_unit_degrees_removed'],N['seconds'],flush=True)
