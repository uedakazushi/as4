from pathlib import Path
import json,sys,subprocess,time,importlib
units=importlib.import_module('8182_known_S21_polynomial_weight_units')
large=json.load(open('work/8215_current_targeted_large_numerators.json'))
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));small=json.load(open(c['cycles'][-1]['fresh_numerator_file']))
assert large['input_raw_sha256']==small['input_raw_sha256']==c['active_raw_sha256']
rs={(r['source'],r['word']):r for r in small['records']+large['records']}
fresh=dict(small,records=list(rs.values()),selected_cells=len(rs));Path('work/8217_current_combined_numerators.json').write_text(json.dumps(fresh))
words={r['word']for r in large['records']};rows=[]
for w in words:
 rr=[r for r in rs.values()if r['word']==w];rr.sort(key=lambda r:(len(r['N']),r['source']))
 chosen=[];tokens=set()
 for r in rr:
  if r['source']not in [178,1470,216,55,1381] and len(chosen)>=3:continue
  tok=tuple(tuple(t)for t in r['N'])
  if tok in tokens:continue
  tokens.add(tok);chosen.append(r)
 rows.append(dict(input_raw_sha256=c['active_raw_sha256'],word=w,records=chosen))
rows.sort(key=lambda r:(max(a+b for a,b,q in r['records'][0]['N']),len(r['records'][0]['N']),r['word']))
start=time.monotonic();candidates=[];reports=[]
for row in rows:
 if time.monotonic()-start>75:break
 base='work/8217_row_'+str(row['word']);inp=base+'_input.json';out=base+'_output.json';Path(inp).write_text(json.dumps(row))
 try:
  p=subprocess.run(['.venv/bin/python','work/8216_lifted_S21_row_ideal.py',inp,out],capture_output=True,text=True,timeout=min(13,80-(time.monotonic()-start)))
  if p.returncode!=0:report=dict(word=row['word'],status='PROCESS_FAILURE_NO_CONCLUSION',stderr=p.stderr[-1000:])
  else:report=json.load(open(out))
 except subprocess.TimeoutExpired:report=dict(word=row['word'],status='TIMEOUT_NO_CONCLUSION')
 reports.append(report)
 print('ROW',row['word'],report['status'],report.get('reason',''),flush=True)
 if report['status'].startswith('POSITIVE'):
  anchors=[]
  for a in report['coefficients']:
   info=units.decompose({(x,y):q for x,y,q in a['polynomial_weight']})
   if info is not None:anchors.append(a['source'])
  report['unit_anchor_source']=anchors[0]if anchors else None
  report['all_unit_anchor_sources']=anchors;candidates.append(report)
  if len(candidates)>=4:break
result=dict(status='BOUNDED_LIFTED_ROW_UNIT_SEARCH_CANDIDATES_REQUIRE_INDEPENDENT_SYMPY_AND_ACTUAL_PREVIEW',input_raw_sha256=c['active_raw_sha256'],candidates=candidates,reports=reports,rows_attempted=len(reports),seconds=time.monotonic()-start,unknown_polynomial_inverse_used=False)
Path('work/8217_actual_lifted_unit_search.json').write_text(json.dumps(result,indent=2)+'\n');print('LIFTED_ACTUAL_SEARCH_DONE',len(candidates),result['seconds'],flush=True)
