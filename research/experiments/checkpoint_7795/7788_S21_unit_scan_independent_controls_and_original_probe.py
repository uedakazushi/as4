from pathlib import Path
import sympy as S,struct,hashlib,json,subprocess,time
k,t=S.symbols('k tau');SF=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1]
for F in SF:
 c,factors=S.factor_list(F,k,t);assert len(factors)==1 and factors[0][1]==1 and S.Poly(factors[0][0],k,t).total_degree()>0
assert len({str(S.Poly(F,k,t).monic().as_expr())for F in SF})==21
C=[{16:-12*k**2*t**3*S.prod(SF[i]for i in[4,7,8,15,16,17,17,18,19,20]),256:t*t*(k+2)*(k+7)},{16:17*k**3*t*S.prod(SF[i]for i in[2,3,5,6,9,10,11,12,13,14]),256:(t-7)*(k+2)},{16:S.Integer(91),256:k+2},{16:k+7}];keys=[10,20,30,6000]
def encode(cols):
 raw=bytearray(struct.pack('<IIII',0x4153344B,0,3,1))
 for key,col in zip(keys,cols):
  raw+=struct.pack('<II',key,len(col))
  for word,F in col.items():
   terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
   for(a,b),n in terms:
    text=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(text))+text
 return raw
exe='work/7787_original_PL_S21_unit_coefficient_scan';raw=encode(C);parent=Path('/tmp/as4-research/7788_S21_unit_control_AS4K.bin');parent.write_bytes(raw);sha=hashlib.sha256(raw).hexdigest();prefix='work/7788_S21_unit_control';args=[exe,str(parent),prefix,sha,'30'];subprocess.run(args,check=True,stdout=subprocess.DEVNULL);R=json.load(open(prefix+'.json'));assert R['all_source_cells_classified']and R['classified_source_cells']==6 and R['unit_cells']==4 and R['distinct_source_keys_with_unit_cells']==3
for r in R['unit_records']:
 F=C[keys.index(r['source_key'])][r['word']];actual=S.Integer(r['QQ_scalar'])*S.prod(F**e for F,e in zip(SF,r['S21_nonnegative_powers']));assert S.expand(F-actual)==0
assert{(r['source_key'],r['word'])for r in R['unit_records']}=={(10,16),(20,16),(30,16),(30,256)}
negative=[]
a=args.copy();a[2]=prefix+'_wrongSHA';a[3]='0'*64;q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('wrong_original_RAW_SHA')
bad=parent.with_name('7788_truncated.bin');bad.write_bytes(raw[:-1]);a=args.copy();a[1]=str(bad);a[2]=prefix+'_truncated';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('truncated_original_input')
CC=[dict(c)for c in C];CC[2][256]=k+3;raw2=encode(CC);bad=parent.with_name('7788_changed_unit_to_unknown.bin');bad.write_bytes(raw2);a=args.copy();a[1]=str(bad);a[2]=prefix+'_changed_to_unknown';a[3]=hashlib.sha256(raw2).hexdigest();subprocess.run(a,check=True,stdout=subprocess.DEVNULL);B=json.load(open(a[2]+'.json'));assert B['unit_cells']==3 and(30,256)not in{(r['source_key'],r['word'])for r in B['unit_records']};negative.append('unit_kplus2_changed_to_unknown_kplus3_with_correct_new_RAW_SHA')
a=args.copy();a[2]=prefix+'_partial';a.append('2');subprocess.run(a,check=True,stdout=subprocess.DEVNULL);B=json.load(open(a[2]+'.json'));assert not B['all_source_cells_classified']and B['classified_source_cells']==2 and B['cell_limit_reached'];negative.append('partial_scan_is_explicitly_incomplete')
Path('work/7788_S21_unit_scan_control_certificate.json').write_text(json.dumps({'status':'PASS_S21_UNIT_COEFFICIENT_SCAN_INDEPENDENT_SYMPY_EXACT_FACTORIZATION_AND_FILTER_CONTROLS','all21_factors_irreducible_distinct_QQ_polynomials':True,'all4_positive_original_coefficients_independently_reconstructed':True,'unknown_kplus7_and_tau_minus7_preserved':True,'tau_minus7_exercises_GF_false_positive_points_and_exact_division_rejection':True,'negative_controls':negative},indent=2)+'\n');print('S21_UNIT_SCAN_INDEPENDENT_CONTROLS_PASS',flush=True)
start=time.monotonic();subprocess.run([exe,'work/6319_three_L_residual_source.bin','work/7788_original_PL_S21_unit_scan','c9c9873e392edc0e4b7f754383d4db4bf966fa13582ad702514aefb2e660db53','45','50000'],check=True);R=json.load(open('work/7788_original_PL_S21_unit_scan.json'));print('S21_ORIGINAL_UNIT_PROBE',R['classified_source_cells'],R['unit_cells'],R['distinct_source_keys_with_unit_cells'],time.monotonic()-start,flush=True)
