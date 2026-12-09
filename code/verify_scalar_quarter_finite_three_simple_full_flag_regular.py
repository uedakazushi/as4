"""Uniform full-flag regularity:whole quadratic cover plus two exceptional fibers."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_full_flag_family import coordinates,matrix,cover_points,COVER_SUBSETS,COVER_TABLE
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
from apolar_linear_filtration import certify_apolar_linear_filtration
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_flag_full');z,t,a=s.symbols('z t a');C=matrix(D,coordinates(z));W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);L=(z+1)*(z+2)*(z*z-2);G=z*L*((z+1)**2+1);points=cover_points(z,t);spaces={0:s.zeros(0,4)}|{j:s.Matrix.vstack(*[points[k].T for k in subset])for j,subset in COVER_SUBSETS.items()};spaces[58]=s.eye(4)
report=certify_quadratic_cover_filtration(list(W),z,t,L,spaces,points,COVER_TABLE,58,G,sample_n=1,sample_t=s.sqrt_mod(-6,1009),sample_prime=1009,sample_i=s.sqrt_mod(-1,1009))
# At z=-1+i one displayed point becomes infinite;use a different exact filtration.
rec=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_full_flag_special_filtration.json').read_text());table={int(j):tuple(edge)for j,edge in rec['filtration'].items()};SS={0:s.zeros(0,4)}|{int(j):s.Matrix([[s.expand(s.sympify(co))for co in row]for row in rows]).xreplace({s.I:a*a})for j,rows in rec['subspaces'].items()};PP=[s.Matrix([s.expand(s.sympify(co))for co in p]).xreplace({s.I:a*a})for p in rec['points']];W0=W.subs(z,-1+s.I).applyfunc(s.expand);independent=certify_apolar_linear_filtration(s.Matrix(list(W0)).xreplace({s.I:a*a}),a,SS,PP,table,rec['full']);assert s.simplify(2/(-1+s.I)-(-1-s.I))==0
certificate={'status':'PASS','scope':'All fullflagfamilyz!=0,-1,-2,+/-sqrt2 areASregular4withHpoly,NakiI,byapolarFrobenius14641andKoszulfiltrations.','whole_localized_cover':report,'point_subsets':COVER_SUBSETS,'point_vectors':[[str(co)for co in p]for p in points],'special_z_minus1plus_i_independent_eighthroot_replay':independent,'other_special_fiber':'z=-1-i is isomorphic by the exact b/c permutation z->2/z.','limitations':['Independent mathematicalaudit,noveltysearch,andglobalclassificationremainopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_full_flag_regular_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:all fullflagcurveparametersregular,fullquadraticcoverandindependentspecialfiltration',flush=True)
