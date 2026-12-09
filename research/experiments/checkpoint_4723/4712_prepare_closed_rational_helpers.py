from pathlib import Path
import inspect
import sys
sys.path.insert(0,'code');import exact_gaussian_number_field as parent
s=inspect.getsource(parent.simplify).replace("('T',tt)","('T',K.norm(tt))").replace('[powers[-1]]+W+[tt]','[powers[-1]]+W+[K.norm(tt)]')
Path('code/exact_gaussian_closed_primitive.py').write_text('"""Primitive changes including linear Gaussian residue factors.\nThe quotient generator is reduced before its coordinate vector is formed.\nParent arithmetic and all pinned higher-degree helpers remain unchanged.\n"""\nfrom exact_gaussian_number_field import Field,fmpq_mat,fmpq,CTX,tt,ii,Z,O\n\n'+s)
s=Path('code/diagonal_fixed_candidate_finite_Koszul.py').read_text().replace('from exact_gaussian_number_field import Field,Wrapped,simplify,CTX,tt,ii,Z,O','from exact_gaussian_number_field import Field,Wrapped,CTX,tt,ii,Z,O\nfrom exact_gaussian_closed_primitive import simplify')
s=s.replace('def verify_fixed_candidate_finite_Koszul(', 'def verify_rational_candidate_finite_Koszul_components(')
s=s.replace(" assert len(out)==len(rec['Gaussian_factors'])\n assert sum(r['degree_over_Qi'] for r in out)==expected_geom", " expected_fields={int(r['factor']) for r in literals if r['n']==rec['n']}\n assert {r['Gaussian_factor'] for r in out}==expected_fields\n assert sum(r['degree_over_Qi'] for r in out)==sum(rec['Gaussian_factors'][j]['degree'] for j in expected_fields)")
Path('code/diagonal_rational_candidate_Koszul_components.py').write_text(s)
s=Path('code/diagonal_fixed_closed_orbit_maps.py').read_text().replace('from exact_gaussian_number_field import simplify,Z,O,ii','from exact_gaussian_number_field import Z,O,ii\nfrom exact_gaussian_closed_primitive import simplify');s=s.replace('def verify_fixed_closed_diagonal_orbit_maps(', 'def verify_rational_closed_diagonal_orbit_maps(');Path('code/diagonal_rational_closed_orbit_maps.py').write_text(s)
print('RATIONAL_CLOSED_CHILD_HELPERS_PREPARED')
