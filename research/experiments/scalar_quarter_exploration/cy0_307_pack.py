import json
from pathlib import Path
p={'constant_cases':json.load(open('work/307_constant.json'))+json.load(open('work/307_boundary.json')),'generic_cases':[]}
for ix,nn in[(3,9),(4,6),(8,6)]:
 rec=p['constant_cases'][ix];W=[['0']*nn for _ in rec['pfaffians']]
 for line in open('work/307_'+rec['name']+'_witness.txt'):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W
for name in ['p_nonzero','p_zero']:
 r=json.load(open('work/307_'+name+'_generic.json'));p['generic_cases'].append({'name':name,'U':r['U'],'kernel':r['N'],'kernel_pivot_columns':r['kernel_pivot'],'kernel_pivot_determinant':r['kernel_determinant'],'constraint_minor':{'rows':r['constraint_rows'],'cols':r['constraint_cols'],'det':r['constraint_determinant']}})
Path('research_inputs/scalar_quarter_three_point_plane_pencil_excluded_witness.json').write_text(json.dumps(p,indent=2)+'\n')
