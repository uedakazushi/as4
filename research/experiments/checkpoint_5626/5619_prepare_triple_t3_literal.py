from pathlib import Path
import json
big=json.load(open('work/5615_triple_t3_exact_linear_annihilators.json'));small=json.load(open('work/5617_triple_t3_reduced_low_degree_membership.json'))['P_in_reduced_Q_times_z'];assert small['inside'];lit={k:big[k]for k in ['selected_source_columns','linear_annihilators','coefficient_matrix']};lit['reduced_degree3_coefficients']=small['coefficients'];Path('work/5619_triple_t3_literal.json').write_text(json.dumps(lit,indent=2)+'\n')
