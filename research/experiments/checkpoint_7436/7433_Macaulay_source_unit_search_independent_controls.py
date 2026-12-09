from pathlib import Path
import json,subprocess,hashlib,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')])
records=[]
for name,gens,want,degree in [('constant',[k+2,2*k+1],True,0),('requires_linear_multiplier',[k*t+1,k*t*t+t+1],True,1),('nonunit_common_factor',[k+2,(k+2)*(t+1)],False,None)]:
 pre='work/7433_'+name;cols=[(10+j,{16:N})for j,N in enumerate(gens)]+[(6000,{16:S.Integer(1)})];raw=encode(cols,len(gens));Path(pre+'_input.bin').write_bytes(raw)
 with open(pre+'_pool.txt','w')as f:subprocess.run(['work/7429_stream_small_source_row_ideal_pools',pre+'_input.bin',pre+'_pool.json',hashlib.sha256(raw).hexdigest()],stdout=f,stderr=subprocess.STDOUT,check=True)
 with open(pre+'_search.txt','w')as f:subprocess.run(['.venv/bin/python','work/7432_bounded_source_row_ideal_Macaulay_search.py','5',pre+'_pool.json',pre],stdout=f,stderr=subprocess.STDOUT,check=True)
 r=json.load(open(pre+'.json'));assert bool(r['winner'])==want
 if want:assert r['winner']['Macaulay_multiplier_degree_bound']==degree and r['winner']['independent_Sympy_QQ_identity']and r['winner']['actual_source_numerator_plusone_rejected']
 records.append(dict(fixture=name,witness_found=want,required_multiplier_degree=degree))
Path('work/7433_Macaulay_source_unit_search_controls.json').write_text(json.dumps(dict(status='PASS_EXACT_SOURCE_ROW_MACAULAY_UNIT_SEARCH_CONSTANT_LINEAR_MULTIPLIER_AND_NONUNIT_COMMON_FACTOR_CONTROLS',controls=records,target_not_used_as_source=True),indent=2)+'\n');print('PASS_MACAULAY_SOURCE_ROW_CONTROLS',flush=True)
