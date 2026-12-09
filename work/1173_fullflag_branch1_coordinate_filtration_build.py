from pathlib import Path
prefix=Path('work/1170_fullflag_branch1_sample_growth.py').read_text().split(';R=')[0]
p=Path('work/1064_simple_edge0_original_apolar_search.py').read_text();tail=p[p.index("W=(D['frame']"):];q='from sympy.polys.matrices import DomainMatrix as DM\n'+prefix+'\nK=s.QQ_I\n'+tail;q=q.replace('1064_simple_edge0_original_apolar_report','1173_fullflag_branch1_coordinate_filtration_report');Path('work/1173_fullflag_branch1_coordinate_filtration.py').write_text(q)
