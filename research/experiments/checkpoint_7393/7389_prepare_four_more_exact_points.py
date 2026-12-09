from pathlib import Path
s=Path('work/7368_multiple_exact_QQ_points.cpp').read_text();s=s.replace('{{5,11},{7,16},{11,19},{13,5},{17,23}}','{{5,13},{5,17},{7,7},{7,11}}');Path('work/7389_four_more_exact_QQ_points.cpp').write_text(s)
s=Path('work/7369_multiple_exact_point_controls.py').read_text().replace('work/7368_multiple_exact_QQ_points','work/7389_four_more_exact_QQ_points').replace('7369_','7389_').replace('FIVE','FOUR').replace('Five','Four');Path('work/7389_four_more_exact_point_controls.py').write_text(s)
import sympy as S,json
points=[(5,7),(5,11),(7,16),(11,19),(13,5),(17,23),(5,13),(5,17),(7,7),(7,11)];monos=[(a,d-a)for d in range(4)for a in range(d+1)];V=S.Matrix([[K**a*T**b for a,b in monos]for K,T in points]);det=V.det();assert det
Path('work/7389_ten_point_cubic_unisolvence.json').write_text(json.dumps(dict(status='PASS_TEN_POINT_TOTAL_DEGREE_THREE_EVALUATION_INTERPOLATION_MATRIX_INVERTIBLE',points=points,monomials=monos,integer_determinant=str(det),scope='Unisolvence for scalar parameter polynomials only; not row identities or classification.'),indent=2)+'\n')
