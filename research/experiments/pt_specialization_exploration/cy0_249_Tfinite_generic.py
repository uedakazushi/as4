import sys,json,sympy as s
sys.path.insert(0,'code')
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
from verify_cy_zero_commutators_four_simple_imaginary_boundary_complete import custom_filtration
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
la,x,g,U,Km,A,B,C,J,D,R=setup();RR=R.subs(normals(la,x,g,1),simultaneous=True).applyfunc(s.cancel)
allowed=[la,la+1,la+2,la+2+2*s.I,la+1-s.I,la+1+s.I,la**2+(1-s.I)*la-s.Rational(2,5)-s.Rational(6,5)*s.I]
result=custom_filtration(RR,s.QQ_I.frac_field(la),allowed,{})
for v in result['Frobenius_pairings']:assert isunit(s.sympify(v['determinant']),allowed)
result['localization_units']=list(map(str,allowed));result['ring']='QQ(i)[lambda] with listed factors inverted; no Koszul claim.'
json.dump(result,open('work/249_Tfinite_generic.json','w'),indent=2)
print('T_GENERIC_FINITE_LOCALIZATION_PASS',flush=True)
