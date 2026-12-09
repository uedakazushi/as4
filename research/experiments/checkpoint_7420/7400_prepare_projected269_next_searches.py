from pathlib import Path
s=Path('work/7391_projected270_ten_point_covector_search.py').read_text()
s=s.replace("projected_drops=set(json.load(open('work/7381_independent_unit_row_relations.json'))['drops']);", "projected_drops=set(json.load(open('work/7381_independent_unit_row_relations.json'))['drops'])|{4144};assert json.load(open('work/7396_actual_degree3_support14_relation_report.json'))['valid_relations']==1;")
s=s.replace('assert len(words)==270','assert len(words)==269').replace("+[x['cache']for x in four_binding['points']]", "+[x['cache']for x in four_binding['points']]+[x['cache']for x in json.load(open('work/7399_extra_two_point_bindings.json'))['points']]").replace('at ten admissible parameter points','at twelve admissible parameter points')
box=s.replace('degree in [1,2,3]','degree in [1,2,3,4]').replace('monomials=[(a,d-a)for d in range(degree+1)for a in range(d+1)]','monomials=[(a,b)for b in range(2)for a in range(4)]').replace('degree=degree,strategy=strategy,variables=nv',"ansatz_shape='bidegree_box_kappa3_tau1',kappa_degree_bound=3,tau_degree_bound=1,degree=degree,strategy=strategy,variables=nv")
Path('work/7400_projected269_bidegree_box_search.py').write_text(box)
# Fixed, known-unit row weights from the minimum exponents across exact anchors.
mini=s.replace("weights[w]=(Fraction(1),[0]*15)if strategy=='unscaled_rows'else(1/a[0],[-e for e in a[1]])", "minimum=[min(frame[key][w][1][i]for key in sourcekeys if w in frame[key])for i in range(15)];weights[w]=(Fraction(1),[-e for e in minimum])").replace('degree=degree,strategy=strategy,variables=nv',"normalization='inverse_anchor_minimum_known_unit_exponents',degree=degree,strategy=strategy,variables=nv")
Path('work/7400_projected269_minimum_unit_degree2_search.py').write_text(mini)
