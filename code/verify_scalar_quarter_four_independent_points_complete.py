"""Assemble the complete four-independent-base-point classification and separate supports."""
from pathlib import Path
from itertools import combinations,permutations
import json,sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_four_independent_points_complete';edges=list(combinations(range(4),2));x,y=s.symbols('x y');V=s.symbols('a b c d');mon=[V[a]*V[b]for a,b in edges]
src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS';charts={r['case']:list(map(s.sympify,r['h']))for r in src['all10_support_charts']};assert len(charts)==10
positive={'edge':'edge_complete','adjacent':'adjacent_support_complete','triangle':'triangle_support_complete','cycle':'cycle_complete','five':'five_edge_complete','six':'six_support_complete'};negative={'matching':'matching_path_excluded','path':'matching_path_excluded','star':'star_support_exclusion','paw':'paw_excluded'}
assert set(positive)|set(negative)==set(charts) and not(set(positive)&set(negative))
for name in set(positive.values())|set(negative.values())|{'six_edge_line_family','edge_matrix_component_complete','edge_nonzero_line_chart_complete'}:
 assert json.loads((ROOT/'certificates'/f'scalar_quarter_{name}_certificate.json').read_text())['status']=='PASS'
def orbit(h):
 support={i for i,v in enumerate(h)if v!=0};return {tuple(sorted(edges.index(tuple(sorted((p[a],p[b]))))for i,(a,b)in enumerate(edges)if i in support))for p in permutations(range(4))}
orbits={name:orbit(h)for name,h in charts.items()};assert len(set.union(*orbits.values()))==63 and sum(map(len,orbits.values()))==63
# The nonzero pair products of a point are exactly the clique on its nonzero coordinates.
clique_types={}
for n in [2,3,4]:
 for vertices in combinations(range(4),n):
  support=tuple(i for i,(a,b)in enumerate(edges)if a in vertices and b in vertices);cases=[name for name,ob in orbits.items()if support in ob];assert len(cases)==1;clique_types.setdefault(n,set()).update(cases)
assert clique_types=={2:{'edge'},3:{'triangle'},4:{'six'}}
qtri=[mon[j]-charts['triangle'][j]*mon[0]for j in range(1,6)];extra=s.Matrix([1,1,1,0]);assert s.Matrix(qtri).subs(dict(zip(V,extra)))==s.zeros(5,1);assert s.Matrix(qtri).jacobian(V).subs(dict(zip(V,extra))).rank()==3
# Triangle products ab=ac=bc force a=b=c for a,b,c nonzero.
assert s.expand(qtri[0]-V[0]*(V[2]-V[1]))==0 and s.expand(qtri[2]-V[1]*(V[2]-V[0]))==0
# Full-support matching products coincide for every point with four nonzero coordinates.
pair_products=[mon[0]*mon[5],mon[1]*mon[4],mon[2]*mon[3]];assert pair_products[0]==pair_products[1]==pair_products[2];assert [charts['six'][0]*charts['six'][5],charts['six'][1]*charts['six'][4],charts['six'][2]*charts['six'][3]]==[y,x,1]
qedge=[mon[j]-charts['edge'][j]*mon[0]for j in range(1,6)];assert all(q.subs({V[2]:0,V[3]:0})==0 for q in qedge)
# Thus the remaining positive supports have exactly the four coordinate points.
four_point_supports=['adjacent','cycle','five','six'];counts={name:sum(v!=0 for v in charts[name])for name in four_point_supports};assert sorted(counts.values())==[2,4,5,6]
for name in four_point_supports:
 for support in orbits[name]:assert len(support)==counts[name]
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete classification for scalar Nakayama +/-i, c1, when the symmetric base locus contains four distinct projectively independent reduced points.','all_support_orbits':{name:len(ob)for name,ob in orbits.items()},'positive_support_dependencies':positive,'excluded_support_dependencies':negative,'noncoordinate_point_clique_types':{str(k):sorted(v)for k,v in clique_types.items()},'base_set_separation':{'edge':'One projective line and two isolated points.','triangle':'Exactly five points, four in a plane and one outside.','adjacent_cycle_five_six':'Exactly four coordinate points; any projective equivalence is monomial, so distinct edge counts2,4,5,6 separate these supports.'},'within_support_separation':'Complete ordinary isomorphism and automorphism theorems279-294 apply; matrix vs exchange edge class and exceptional cycle point are separated there.','merged_five_six_family':'A_u, u in k minus {2}, with u=-2 the unique five-edge member and all other values full-six.','limitations':['No assertion that every c1 symmetric base locus contains four independent reduced points.','Other c1 base configurations, c0 and the remaining global spectra remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all ten supports covered and all cross-support ordinary isomorphisms separated')
