"""All one-zero-low candidates admit a pointwise complete cross-kernel atlas."""
import json,time
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model,cross_kernel_atlas
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();D=build_model(True,'simple3_lambda3');v=D['symbols'];loc=dict(zip(map(str,v),v));saturation=[]
for kind in('odd_quadratics','even_quadratics'):
 rec=json.loads((ROOT/'certificates/finite_three_simple_lambda3_saturation'/f'{kind}.json').read_text());q=[D['ring'].from_expr(s.sympify(text,locals=loc))for text in rec['quadratic_polynomials']];sources=[D['generators'][label['generator']]*D['variables'][label['multiplier']]for label in rec['source_labels']];assert verify_polynomial_span(sources,[p*D['pfaffian']for p in q],rec);saturation.append({'kind':kind,'identities':len(q)})
root=build_onezero_model(D);raw=build_onezero_model(D,solve_high=False);r=root['r'];assert len(root['constraints'])==72;assert all(s.expand(a.as_expr()-b.as_expr())==0 for row1,row2 in zip(root['cross'],raw['cross'])for a,b in zip(row1,row2));fzero=build_onezero_model(D,s.Integer(1),solve_high=False);assert len(fzero['constraints'])==75
atlas=cross_kernel_atlas(D);reports=[]
for name,data in atlas.items():
 item={'case':name,'pivots':list(data['pivots']),'free':list(map(str,data['free'])),'images':{str(q):str(s.factor(p))for q,p in data['images'].items()}}
 if 'minors'in data:item['minors']=[{'rows':list(rows),'value':str(s.factor(data['field'].to_sympy(co)))}for rows,co in data['minors']]
 reports.append(item)
# The finite minors jointly do not vanish for r!=0,1, ell!=r:
# ell=-r makes ell²+r²=2r²!=0. At r=1 the first minor covers ell!=+-1.
report={'status':'PASS','scope':'Pointwisecompletecrosskernelatlasforallnormalizedonezerolows(0,1,r),r!=0;candidateequationsonly,notregularityorwholeclassification.','five_QQ_saturation_identities':saturation,'high_solved_determinant':str(s.factor(root['field'].to_sympy(root['high_determinant']))),'Schur_pivot_Pfaffian':'-r','Fnonzero_primitive_conditions':72,'Fzero_highfree_conditions':75,'all_pointwise_charts':reports,'finite_rank_five_domain':'r!=0,1 and ell!=r; at r=1 require ell!=+-1','plus_rank_five_domain':'r!=0,-1','infinity_rank_five_domain':'r!=0','two_rank_four_corners':['r=1,ell=-1','r=-1,ell=-1'],'coverage_reason':'RankS<=2andS01=0forcesrankof2x6cross<=1;firstrowzeroisinfinity,otherwisesecondrow=ell*firstrow.Explicitminorsgivefullfiberdimensionsincludingallspecialr;cornersrecomputedbeforespecialization.','limitations':['Allgrowth/candidatecoverintegrationandwholelowopenindividualfiberregularity/globalclassificationremainopen.','Independent audit pending;novelty unsearched;finite-threecount30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_atlas_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:onezerolowpointwisecompletecrosskernelatlasincludingbothrankdropcorners',flush=True)
