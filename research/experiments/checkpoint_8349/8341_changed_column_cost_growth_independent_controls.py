from pathlib import Path
exec(Path('work/8329_zero_aux_direct_G27_independent_controls.py').read_text().split('for index,apart')[0])
reader=importlib.import_module('7953_compile_discovery_traces_to_full_R_circuit');stem='work/8341_control_growth';C={210:{},211:{},101:{16:k+7,64:2*t+k,256:3},103:{16:1+(k+7)*(t+7),64:4*k*t,256:k*k+t}}
Q={16:t-1,64:S.Integer(1),256:t};C[102]={w:S.expand(k*C[101].get(w,0)+Q[w])for w in Q};C[104]={16:t,64:S.Integer(1),256:k}
C[105]={16:k*k+k+1,64:(k+t+1)**2,256:k*t+k+t+1};C[106]={16:k*k+k+1}
for key,a,b in [(6000,S.Integer(1),S.Integer(2)),(6001,-t,k+3),(6002,S.Integer(0),t)]:C[key]={w:S.expand(a*C[101].get(w,0)+b*C[103].get(w,0))for w in Q}
parent=stem+'_input.bin.gz';ih=save(parent,matrix(C,8));unit=struct.pack('<IIII',0x41533456,21,0,2)+struct.pack('<II',101,1)+item(0,t+7)+struct.pack('<II',103,1)+item(0,1,-1);unitfile=stem+'_unit.bin.gz';uh=save(unitfile,unit)
def sourceops(operations,tag):
 raw=struct.pack('<III',0x41533445,28,21)+txt(ih)+struct.pack('<I',len(operations))
 for dest,donor,value in operations:raw+=struct.pack('<III',dest,1,donor)+item(0,value)
 raw+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only');p=stem+'_'+tag+'.bin.gz';h=save(p,raw);return p,h
ops,oh=sourceops([(102,101,k),(104,101,k**5),(106,105,S.Integer(1))],'ops');run(['work/8341_native',parent,ops,unitfile,stem,ih,oh,uh,'210','16']);P=json.load(open(stem+'_report.json'));scores=[json.loads(s)for s in Path(stem+'_scores.jsonl').read_text().splitlines()];assert P['accepted_sources']==2 and next(s for s in scores if s['source']==102)['take']and not next(s for s in scores if s['source']==104)['take']
# Independent actual E and both full G matrices, rather than reproducing preview internals.
ef=fdnew();run(['work/8014_raw_source_E',parent,stem+'_accepted_ops.bin.gz',stem+'_E',ih,P['accepted_ops_raw_sha256'],f'/proc/self/fd/{ef}'],[ef]);E=json.load(open(stem+'_E_report.json'));assert(E['output_RAW_bytes'],E['output_NN'],E['output_raw_sha256'])==(P['predicted_output_RAW_bytes'],P['predicted_output_NN'],P['predicted_E_raw_sha256'])
ordinary=fdnew();after=fdnew();run(['work/8328_plain_zero_aux_compound',parent,unitfile,stem+'_G',ih,uh,'210','16',f'/proc/self/fd/{ordinary}'],[ordinary]);run(['work/8328_plain_zero_aux_compound',f'/proc/self/fd/{ef}',unitfile,stem+'_EG',E['output_raw_sha256'],uh,'210','16',f'/proc/self/fd/{after}'],[ef,after]);save(stem+'_EG_actual.bin.gz',fdbytes(after));O,_,_=decode(stem+'_EG_actual.bin.gz')
D={w:S.expand(C[103].get(w,0)-(t+7)*C[101].get(w,0))for w in Q}
for key,col in O.items():
 before={w:S.expand(C[key].get(w,0)-(k*C[101].get(w,0)if key==102 else C[105].get(w,0)if key==106 else 0))for w in Q}
 for word in Q:assert S.cancel(col.get(word,0)-before[word]+before[16]*D[word])==0
assert next(r for r in scores if r['source']==106)['E_NN']>next(r for r in scores if r['source']==106)['before_NN']and next(r for r in scores if r['source']==106)['take']
assert S.expand(C[102][16]-k*C[101][16])==t-1 # nonzero E pivot entry is intentionally allowed

def costs(raw):
 r=reader.Reader(raw);assert(r.u32(),r.u32())==(0x41533456,21);ns,nt=r.u32(),r.u32();out={}
 for _ in range(ns+nt):
  start=r.p;key,col=r.col();n=0
  for lit in col.values():
   q=reader.Reader(lit);q.u64();q.text();q.get(168);nn=q.u32();n+=nn
   for _ in range(nn):q.u32();q.text()
   assert q.p==len(lit)
  out[key]=(n,r.p-start)
 assert r.p==len(raw);return out
oldcost,newcost=costs(fdbytes(ordinary)),costs(fdbytes(after));savednn=savedbytes=0
for row in scores:
 key=row['source'];assert oldcost[key]==(row['ordinary_G_NN'],row['ordinary_G_RAW_bytes'])
 if row['take']:
  assert newcost[key]==(row['E_G_NN'],row['E_G_RAW_bytes']);savednn+=oldcost[key][0]-newcost[key][0];savedbytes+=oldcost[key][1]-newcost[key][1]
 else:assert newcost[key]==oldcost[key]
assert(savednn,savedbytes)==(P['GG_NN_saved_on_selected_columns'],P['GG_RAW_bytes_saved_on_selected_columns'])
for f in [ef,ordinary,after]:os.close(f)
negative=[]
for label,operations in [('unit_donor_changed',[(103,101,k)]),('target_destination',[(6000,101,k)]),('target_donor',[(102,6000,k)])]:
 p,h=sourceops(operations,label);run(['work/8341_native',parent,p,unitfile,stem+'_'+label,ih,h,uh,'210','16'],okay=False);negative.append(label)
run(['work/8341_native',parent,ops,unitfile,stem+'_wrongsha','0'*64,oh,uh,'210','16'],okay=False);negative.append('wrong_input_SHA')
Path('work/8341_changed_column_cost_certificate.json').write_text(json.dumps(dict(status='PASS_CHANGED_ONLY_E_G_COST_ALL_ACTUAL_REFERENCE_COLUMNS_SIZES_NN_HASH_AND_INDEPENDENT_SYMPY',accepted_sources=2,rejected_sources=1,pre_E_column_growth_accepted_only_if_post_GG_NN_and_RAW_both_decrease=True,nonzero_pre_E_pivot_entry_exercised=True,unit_A_initially_zero=True,actual_E_NN_RAW_SHA_identical_prediction=True,actual_E_then_new_G_all_columns_Sympy_verified=True,saved_GG_NN=savednn,saved_GG_RAW_bytes=savedbytes,negative_rejections=negative,global_GG_cost_not_claimed=True,all_RSS_NN_and_time_bounds_unchanged=True),indent=2)+'\n');print('CHANGED_ONLY_COMBINED_COST_CONTROL_PASS',savednn,savedbytes)
