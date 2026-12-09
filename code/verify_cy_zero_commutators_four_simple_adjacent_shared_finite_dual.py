"""All algebraic parameters of the T family, finite dual only.
This does not assert Koszulity or AS regularity at unproved specializations.
"""
from pathlib import Path
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
from verify_cy_zero_commutators_four_simple_imaginary_boundary_complete import custom_filtration
from verify_cy_zero_commutators_four_simple_zero_fifth_open_complete import constant_filtration
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit


def main():
    la,x,g,U,Km,A,B,C,J,D,R=setup()
    RR=R.subs(normals(la,x,g,1),simultaneous=True).applyfunc(s.cancel)
    quadratic=la**2+(1-s.I)*la-s.Rational(2,5)-s.Rational(6,5)*s.I
    allowed=[la,la+1,la+2,la+2+2*s.I,la+1-s.I,la+1+s.I,quadratic]
    assert all(isunit(v.as_numer_denom()[1],[la,la+1]) for v in RR)
    result=custom_filtration(RR,s.QQ_I.frac_field(la),allowed,{})
    assert result['dimensions']==[1,4,6,4,1,0]
    for entry in [result['orthogonal_relations'],*result['quotient_reports']]:
        for value in entry['values']:assert isunit(s.sympify(value),allowed)
    for v in result['Frobenius_pairings']:assert isunit(s.sympify(v['determinant']),allowed)
    result['localization_units']=list(map(str,allowed))
    result['ring']='QQ(i)[lambda] with exactly the listed factors inverted'
    result.pop('colon_edges');result.pop('ideal_Hilbert_vectors');result.pop('ideal_reports')
    print('T finite dual localized generic computation PASS',flush=True)
    root_plus=(-1+s.I+s.sqrt((8+14*s.I)/5))/2
    root_minus=(-1+s.I-s.sqrt((8+14*s.I)/5))/2
    assert s.expand((la-root_plus)*(la-root_minus)-quadratic)==0
    roots=[s.Integer(-2),-2-2*s.I,-1+s.I,-1-s.I,root_plus,root_minus]
    special=[]
    for index,root in enumerate(roots):
        K=s.QQ_I if index<4 else s.QQ.algebraic_field(s.I,root)
        assert K.from_sympy(root)!=K.zero and K.from_sympy(root+1)!=K.zero
        actual=RR.subs(la,root).applyfunc(s.cancel)
        check=constant_filtration(actual,K,{})
        assert check['dimensions']==[1,4,6,4,1,0]
        for pair in check['Frobenius_pairings']:assert K.from_sympy(s.sympify(pair['determinant']))!=K.zero
        check.pop('colon_edges');check.pop('ideal_Hilbert_vectors');check.pop('ideal_reports')
        check['ring']=str(K)
        special.append({'parameter':str(root),'finite_dual':check})
        print('T finite dual exceptional parameter',index,'PASS',flush=True)
    negative=R.subs(normals(la,x,g,-1),simultaneous=True)
    assert all(s.cancel(a.xreplace({s.I:-s.I})-b)==0 for a,b in zip(RR,negative))
    root=Path(__file__).resolve().parents[1]
    dependency=json.loads((root/'certificates/cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction_certificate.json').read_text())
    assert dependency['status']=='PASS'
    out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
         'scope':'Entire T_eta(lambda), lambda !=0,-1, eta=+-1; includes non-Koszul lambda=-2.',
         'localized_finite_dual':result,'all_exceptional_parameters':special,
         'all_dimensions':[1,4,6,4,1,0],
         'conclusion':'Every quadratic dual is finite graded Frobenius with Hilbert polynomial1+4t+6t^2+4t^3+t^4.',
         'nonkoszul_parameter':'lambda=-2: verifier242 gives dim(T_4)>=37>35; Koszul duality would give35.',
         'remaining':'AS regularity for remaining algebraic lambda requires a proof of Koszulity; it is not inferred from finite Frobenius structure.',
         'limitations':['P family specializations, other global strata, independent audit, novelty and complete classification remain open.']}
    (root/'certificates/cy_zero_commutators_four_simple_adjacent_shared_finite_dual_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print('PASS: every T finite dual is Frobenius; Koszulity is a separate unresolved condition')


if __name__=='__main__':main()
