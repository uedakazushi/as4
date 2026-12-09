from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly
import json,gzip,struct,hashlib,subprocess,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);assert json.load(open('work/7500_saved_source_cell_projection_controls.json'))['status'].startswith('PASS_');M=json.load(open('work/7492_exact_lazy259_block_projection_manifest.json'));D=json.load(open('work/7462_actual_virtual_delta_squared_projection_source_row_pools.json'));binding=json.load(open('work/7462_actual_virtual_delta_squared_projection_pipeline_binding.json'));assert D['logical_child_raw_sha256']==binding['virtual_child_raw_sha256'];P=json.load(open('work/7497_actual_second_triangular_multipliers_report.json'));assert P['all_multiplier_ZZ_identities']==637 and P['actual_target_multiplier_plusone_rejections']==3 and P['parent_raw_sha256']==M['projection']['physical_base_raw_sha256'];L1=decode('work/7461_actual_exact_multiplier_prepass_multipliers.bin.gz');L2=decode('work/7497_actual_second_triangular_multipliers_multipliers.bin.gz');TL=decode('work/7488_actual_three_targets_second_projection_multipliers.bin.gz');p1,p2=M['projection']['delete_rows'];assert set(L1)==set(L2)
for key,C in TL.items():assert C==L2[key]
weightpaths=['work/7444_actual_delta_squared_source_combination.json','work/7483_virtual260_tau_square_tau_minusfour_unit_search.json'];dual_checks=0
for i,L in enumerate([L1,L2]):
 for j,path in enumerate(weightpaths):
  terms=[]
  for a in json.load(open(path))['winner']['weights']:
   c=L[a['source_key']]
   if not c:continue
   q,e,F=next(iter(c.values()));terms.append((q*Fraction(a['q']),[x+y for x,y in zip(e,a['known_factor_powers'])],F*fmpz_mpoly(a['unknown_numerator'],ctx)))
  if i==j:terms.append((Fraction(-1),[0]*15,ctx.constant(1)))
  assert not terms or not zz(terms);dual_checks+=1
cells={};bycell={};validsource=set(json.load(open('work/7467_virtual_point57_finite_matrix.json'))['source_keys'])
for row in D['pools']:
 for entry in row['entries']:
  key=entry['source_key'];word=row['row'];assert key in validsource and(key,word)not in bycell;v=(Fraction(entry['q']),tuple(entry['known_factor_powers']),fmpz_mpoly(entry['N'],ctx));cells.setdefault(key,{})[word]=v;bycell[key,word]=v
raw=bytearray(struct.pack('<4I',0x41533456,15,len(cells),0))
def u32(x):raw.extend(struct.pack('<I',x))
def string(x):v=str(x).encode();u32(len(v));raw.extend(v)
for key,col in sorted(cells.items()):
 u32(key);u32(len(col))
 for w,(q,e,F)in sorted(col.items()):
  raw.extend(struct.pack('<Q',w));string(q);raw.extend(struct.pack('<15q',*e));terms=sorted(F.to_dict().items(),reverse=True);u32(len(terms))
  for(x,y),co in terms:u32(int(x)+(int(y)<<8));string(co)
file='work/7501_verified_virtual260_source_cell_snapshot.bin.gz';Path(file).write_bytes(gzip.compress(raw,compresslevel=6,mtime=0));assert decode(file)==cells;sha=hashlib.sha256(raw).hexdigest();prefix='work/7501_actual_lazy259_saved_source_cell_projection';args=['work/7499_project_saved_source_cells_with_external_multipliers',file,'work/7487_exact_second_virtual_source.bin.gz','work/7497_actual_second_triangular_multipliers_multipliers.bin.gz',str(p2),prefix,sha,P['virtual_source_raw_sha256'],P['multipliers_raw_sha256']]
with open(prefix+'.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=300)
R=json.load(open(prefix+'_source_pools.json'));assert R['all_saved_cell_ZZ_identities']==len(bycell)==1493 and R['real_nonpivot_plusone_rejections']==1 and R['input_raw_sha256']is None;R['exact_lazy_matrix_expression_sha256']=M['expression_sha256'];R['input_parent_logical_raw_sha256']=binding['virtual_child_raw_sha256'];R['actual_all_source_target_multiplier_certificate']='work/7497_actual_second_triangular_multipliers_report.json';R['input_pool_compressed_or_text_sha256']=hashlib.file_digest(open('work/7462_actual_virtual_delta_squared_projection_source_row_pools.json','rb'),'sha256').hexdigest();R['input_snapshot_literal_source_values_independently_decoded_equal']=True;R['two_by_two_source_combination_multiplier_dual_ZZ_checks']=dual_checks;R['actual_three_target_multipliers_equal_independent_target_only_run']=True;Path(prefix+'_source_pools.json').write_text(json.dumps(R,indent=2)+'\n');r=dict(status='PASS_ACTUAL_1493_SAVED_SOURCE_CELLS_EXACT_LAZY259_PROJECTION_FULL637_MULTIPLIERS_AND_FOUR_TRIANGULAR_DUAL_ZZ_BINDINGS',input_saved_source_cells=len(bycell),source_keys=len(cells),known_unit_source_entries=R['all_source_known_unit_entries'],retained_bounded_pool_cells=sum(len(r['entries'])for r in R['pools']),source_pool=prefix+'_source_pools.json',two_by_two_dual_ZZ_checks=dual_checks,all_three_actual_target_multipliers_equal=True,input_snapshot_raw_sha256=sha,seconds=time.monotonic()-start,scope='Exact saved cells only. Missing cells remain unknown. No whole lazy259 matrix RAW or source-count-nonzero claim.');Path('work/7501_actual_lazy259_source_pool_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['known_unit_source_entries'],r['retained_bounded_pool_cells'],r['seconds'],flush=True)
