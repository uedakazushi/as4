import json
from pathlib import Path
out=[]
for name in ['n1_b','n1_b_pzero','n1_bd','n1_bd_pzero']:
 rec=json.loads(Path('work/317_'+name+('_pf.json'if name=='n1_bd_pzero'else'_full.json')).read_text());rec['name']=name;rec['patch']=json.loads(Path('work/317_'+name+'_patches.json').read_text())[0]
 if name=='n1_bd_pzero':rec['witness']=[[int(j)-1,int(k)-1,q]for j,k,q in[l.split('|',2)for l in Path('work/317_n1_bd_pzero_witness.txt').read_text().splitlines()]]
 out.append(rec)
rec=json.loads(Path('work/317_n1_d_full.json').read_text());rec['name']='n1_d';rec['patches']=json.loads(Path('work/318_n1_d_patches.json').read_text())[1:3];out.append(rec)
constants=json.loads(Path('work/318_constant.json').read_text());constants[1]['witness']=[[int(j)-1,int(k)-1,q]for j,k,q in[l.split('|',2)for l in Path('work/318_n1_d_pqzero_t1_witness.txt').read_text().splitlines()]]
Path('research_inputs/scalar_quarter_two_point_first_net_square_flags_excluded_witness.json').write_text(json.dumps({'families':out,'constants':constants},indent=2)+'\n')
