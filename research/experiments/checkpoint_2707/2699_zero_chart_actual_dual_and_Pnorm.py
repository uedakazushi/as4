from pathlib import Path
ns={};exec(Path('work/2695_zero_v11_quadratic_candidate_growth.py').read_text().split('primal=')[0],ns);globals().update(ns)
from exact_multivariate_hilbert import quotient
norm=B.to_fraction_field(K,P.norm());assert norm==K.from_sympy(r**3*(r**3-8)**5/32768);print('EXACT_ZERO_CHART_P_NORM_PASS',s.factor(K.to_sympy(norm)),flush=True)
data={k:{j:R.data[j][k]for j in range(16)if R.data[j][k]}for k in range(6)};co,free,piv=quotient(data,16,F);assert len(free)==10
dual=[[(i,j,co[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if co[4*i+j].get(k)]for k in range(10)]
H,steps=hilbert(dual,F,5);print('ACTUAL_ZERO_CHART_GENERIC_QUADRATIC_DUAL_H',H,time.monotonic()-start,flush=True)
Path('work/2699_zero_chart_actual_dual_and_Pnorm.json').write_text(json.dumps({'status':'ACTUAL_ORIGINAL_P_NORM_AND_GENERIC_DUAL_GROWTH','P_norm':'r³(r³-8)^5/32768','H_dual':H,'steps':steps,'seconds':time.monotonic()-start,'scope':'Original dual, generic field only. Not a Koszul/AS proof.'},separators=(',',':'))+'\n')
