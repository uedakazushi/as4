from pathlib import Path
s=Path('work/4663_closed_candidate_finite_algebras.py').read_text().replace("for value in ['5']:","for value in ['-3/2']:").replace('4663_closed_n','4707_closed_n').replace('4663_closed_candidate_finite_algebras.json','4707_candidate_finite_algebra.json');Path('work/4707_candidate_finite_algebra.py').write_text(s)
for old,new in [('4665_n5_point_multiplicities','4707_point_multiplicities'),('4665_n5_reduced_coordinates','4707_reduced_coordinates'),('4665_n5_finite_filtration','4707_finite_filtration'),('4665_n5_orbit_maps','4707_orbit_maps')]:
 s=Path('work/'+old+'.py').read_text().replace("for value in ['5']:","for value in ['-3/2']:").replace("value in ['5']","value in ['-3/2']").replace('4663_closed_n','4707_closed_n')
 for a,b in [('4665_n5_point_multiplicities','4707_point_multiplicities'),('4665_n5_reduced_coordinates','4707_reduced_coordinates'),('4665_n5_finite_filtration','4707_finite_filtration'),('4665_n5_orbit_maps','4707_orbit_maps')]:s=s.replace(a,b)
 Path('work/'+new+'.py').write_text(s)
