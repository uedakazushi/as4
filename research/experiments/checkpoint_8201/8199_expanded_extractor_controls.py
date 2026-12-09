from pathlib import Path
import json,subprocess,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
mons=[k**a*t**(d-a)for d in range(12)for a in range(d+1)][:70];N=sum(mons);C={10:{16:N},20:{64:k**13+t+7},30:{256:S.Integer(1)},6000:{16:k+9}};base='work/8199_expanded';parent=base+'_input.bin.gz';ih=save(parent,matrix(C,3))
def run(args,ok=True):
 p=subprocess.run(args,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(p.stdout,p.stderr)
run(['work/7988_codec',parent,base+'_old',ih]);run(['work/8198_native',parent,base+'_new',ih]);a=json.load(open(base+'_old.json'));b=json.load(open(base+'_new.json'));assert len(a['records'])==0 and len(b['records'])==2 and b['known_unit_source_cells']==1 and b['max_numerator_terms']==128 and b['max_total_degree']==16
for r in b['records']:assert S.Poly.from_dict({(a,c):S.Integer(n)for a,c,n in r['N']},k,t,domain='ZZ')==S.Poly(C[r['source']][r['word']],k,t,domain='ZZ')
assert {r['source']:r['NN']for r in b['source_mass']}=={10:70,20:3,30:1}and b['all_NN']==76
assert sorted(b['source_cell_sizes'])==[[10,16,70,11],[20,64,3,13],[30,256,1,0]]
run(['work/8198_native',parent,base+'_bad_hash','0'*64],False)
Path('work/8199_expanded_extractor_certificate.json').write_text(json.dumps(dict(status='PASS_EXPANDED_NUMERATOR_EXTRACTOR_EXACT_SYMPY_RECORDS_SOURCE_MASS_ALL_CELL_SIZES_AND_WHOLE_SHA',new_term_cap=128,new_degree_cap=16,per_row_unique_numerator_cap_unchanged=64,new_70_term_and_degree13_records_admitted=True,old_extractor_misses_same_records=True,unit_count_all_NN_and_source_sizes_checked=True,whole_input_SHA_required=True,large_actual_extraction_not_yet_run=True),indent=2)+'\n');print('EXPANDED_EXTRACTOR_CONTROLS_PASS')
