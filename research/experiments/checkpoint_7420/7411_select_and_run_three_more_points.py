from pathlib import Path
import json,sympy as S,subprocess
base=json.load(open('work/7394_projected270_degree3_ten_point_full.json'));points=[tuple(x)for x in base['closed_points']]+[(19,29),(23,31)];monos=[(a,d-a)for d in range(5)for a in range(d+1)];V=lambda pts:S.Matrix([[K**a*T**b for a,b in monos]for K,T in pts]);rank=V(points).rank();assert rank==12;selected=[]
for pt in [(5,19),(7,13),(11,7),(11,11),(13,7),(29,37),(31,41)]:
 new=V(points+[pt]).rank()
 if new>rank:points.append(pt);selected.append(pt);rank=new
 if rank==15:break
assert len(points)==15 and len(selected)==3;det=V(points).det();assert det;inventory=json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors'];k,t=S.symbols('k tau');factors=[S.sympify(x,locals={'k':k,'tau':t})for x in inventory]
for K,T in points:assert all(x.subs({k:K,t:T})!=0 for x in factors)
Path('work/7411_fifteen_point_quartic_unisolvence.json').write_text(json.dumps(dict(status='PASS_FIFTEEN_ADMISSIBLE_POINTS_UNISOLVENT_FOR_SCALAR_TOTAL_DEGREE_FOUR',points=points,new_points=selected,integer_determinant=str(det),monomials=monos,scope='Scalar parameter interpolation only; no column relation or classification.'),indent=2)+'\n')
p=json.load(open('work/7403_actual_one_degree3_unit_row_projection_report.json'));args=['work/7397_generic_exact_QQ_points','work/7403_actual_one_degree3_unit_row_projection_factorized.bin.gz','work/7411_actual_projected269_three_more_points',p['output_raw_sha256']]+[str(x)for pt in selected for x in pt]
with open('work/7411_actual_projected269_three_more_points.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=600)
print('THREE_MORE_POINTS_COMPLETE',selected,flush=True)
