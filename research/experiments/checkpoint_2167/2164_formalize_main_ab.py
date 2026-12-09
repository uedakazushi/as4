from pathlib import Path
import json
r=json.load(open('work/2162_main10_linear_filtration.json'));w={'points':r['points'],'subspaces':{str(j):r['subspaces'][j] for j in [0]+list(map(int,r['filtration']))},'filtration':r['filtration'],'full':r['full']};Path('research_inputs/scalar_quarter_two_point_unbalanced_double_main_ab_filtration.json').write_text(json.dumps(w,indent=2)+'\n')
