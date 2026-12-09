from pathlib import Path
import json,hashlib,subprocess,struct,gzip,runpy,sympy as S
k,t=S.symbols('k tau');D=t*(t-2);keys=[1,2,3,6000,6001,6002];cols=[{16:7*k*D,256:7*(k+2)*D},{16:3*t*D,256:3*(t-1)*D},{16:(k+2)*t},{16:k+1},{256:t-1},{256:(t+7)*(t-1)}];raw=bytearray(struct.pack('<IIII',0x4153344B,0,3,3))
for key,col in zip(keys,cols):
 raw+=struct.pack('<II',key,len(col))
 for word,F in col.items():
  terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
  for(a,b),n in terms:
   text=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(text))+text
parent=Path('/tmp/as4-research/7760_signed_kappa_control_AS4K.bin');parent.write_bytes(raw);sha=hashlib.sha256(raw).hexdigest();words=Path('work/7760_control_words.txt');words.write_text('2\n16\n256\n');P=1000000007;QQread=runpy.run_path('work/7682_exact_fixed_QQ_matrix_codec_and_controls.py')['decode_fixed_QQ_matrix'];GFread=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix'];checks=0
for K in[-2,5,-5]:
 prefix='/tmp/as4-research/7760_signed_kappa_'+str(K)
 for mode,args in [('QQ',['work/7759_export_original_QQ_signed_kappa',str(parent),str(words),prefix+'_QQ',sha,str(K)]),('GF',['work/7759_export_original_GF_signed_kappa',str(parent),str(P),str(words),prefix+'_GF',sha,str(K)])]:subprocess.run(args,check=True,stdout=subprocess.DEVNULL)
 Q=QQread(prefix+'_QQ_matrix.bin.gz');G=GFread(prefix+'_GF_matrix.bin.gz');assert Q['kappa']==G['kappa']==K;sf=[t,t-2,t-4,(K+1)**2-K*t,(K+5)*t+6-6*K,(5*K+1)*t+6*K-6];sf=[f if S.degree(f,t)==1 else t for f in sf];assert Q['known_linear_factors']==[[int(S.expand(f).coeff(t,0)),int(S.expand(f).coeff(t,1))]for f in sf]
 for c,C,g in zip(Q['columns'],cols,G['columns']):
  assert c['scale']==g['known_unit_scale_exponents']
  for row,w in enumerate([16,256]):
   expected=S.cancel(S.sympify(C.get(w,0)).subs(k,K)*S.prod(f**e for f,e in zip(sf,c['scale'])));den,N=c['values'][row];actual=sum(S.Rational(n,den)*t**i for i,n in enumerate(N));assert S.cancel(actual-expected)==0;assert g['polynomial_coefficients'][row]==[n*pow(den,-1,P)%P for n in N];checks+=1
 assert all(not N for den,N in Q['columns'][2]['values'])if K==-2 else True
 subprocess.run(['work/7759_reduce_QQ_to_GF',prefix+'_QQ_matrix.bin.gz',str(P),prefix+'_reduced',Q['raw_sha256']],check=True,stdout=subprocess.DEVNULL);assert json.load(open(prefix+'_reduced_report.json'))['output_raw_sha256']==G['raw_sha256']
 if K==-2:
  GF=prefix+'_GF_matrix.bin.gz';QQ=prefix+'_QQ_matrix.bin.gz';base=prefix;Qm=Q;Gm=G
prefix=base+'_short';subprocess.run(['work/7759_pure_short_GF_profile',GF,prefix,'2',Gm['raw_sha256']],check=True,stdout=subprocess.DEVNULL);profile=json.load(open(prefix+'_profile_report.json'));out=base+'_Dixon';subprocess.run(['work/7759_pure_exact_QQ_short_solve',QQ,prefix+'_profile.bin.gz',out,Qm['raw_sha256'],profile['profile_raw_sha256'],'dixon'],check=True,stdout=subprocess.DEVNULL);W=json.load(open(out+'_report.json'));subprocess.run(['work/7759_verify_QQ_identities',QQ,out+'_witness.bin.gz',out+'_full',Qm['raw_sha256'],W['witness_raw_sha256']],check=True,stdout=subprocess.DEVNULL);R=json.load(open(out+'_full_report.json'));assert R['specialization_kappa']==-2 and R['QQ_polynomial_identities']==6
b=bytearray(gzip.open(prefix+'_profile.bin.gz','rb').read());b[16:24]=struct.pack('<q',5);bad=base+'_wrongK_profile.gz';Path(bad).write_bytes(gzip.compress(b,mtime=0));q=subprocess.run(['work/7759_pure_exact_QQ_short_solve',QQ,bad,base+'_wrongK',Qm['raw_sha256'],hashlib.sha256(b).hexdigest(),'dixon'],capture_output=True,text=True);assert q.returncode and 'context' in q.stderr
Path('work/7760_signed_kappa_export_and_solver_control_certificate.json').write_text(json.dumps({'status':'PASS_SIGNED_KAPPA_DIRECT_GF_QQ_EXPORT_PURE_SOLVER_AND_ALL_IDENTITY_CONTROLS','independent_Sympy_polynomial_cells':checks,'signed_integer_specializations':[-2,5,-5],'constant_H_factor_replaced_only_by_known_tau':True,'specialized_zero_source_exercised':True,'unknown_tau_plus7_retained':True,'QQ_GF_entire_RAW_byte_equality_all3':True,'exact_QQ_identities':6,'correct_new_hash_wrong_profile_kappa_rejected':True},indent=2)+'\n');print('SIGNED_KAPPA_EXPORT_AND_SOLVER_CONTROLS_PASS',flush=True)
