#!/usr/bin/env python3
"""Parent-only open excludes all original intrinsic ratios except+i.

Literal original-Q circuits and actual indexed determinant/resultant
identities are distinguished from expanded polynomial computations.
"""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_uniform_ratio_resultant import run
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

PRIOR='certificates/first_I_diagonal_parent_ratio_polynomial_minimal_basis_and_uniform_closed_ratio_ranks.json.gz'
GHOST='certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz'
CERT='certificates/first_I_diagonal_parent_only_resultant_open_all_other_intrinsic_ratios_original_AS_exclusion_bounded_circuits.json.gz'


def compute():
 st=time.monotonic();prior=archive(PRIOR);old=archive(GHOST)
 for data in[prior,old]:
  for p,h in data['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 a=run();assert a['all15_original_ghost_square_coefficients_exact_zero']and a['all12_original_ghost_column_identities_exact'];assert a['column_ratio_degree_upper_bounds']==[0,0,1,2,1,2,2,3,4];assert a['proper_common_finite_nonzero_resultant_witness']['actual_Sylvester30_determinant']==349
 termcount=sum(len(row)for row in a['actual_original_quadratic_circuit_terms']);cellcount=12*4*3;ops=4*9*9*termcount;assert cellcount<=2000000 and ops+a['native_products']<1000000;assert old['fresh_ghost_actual_C_rank4_factorization']['all144_actual_C_factorization_coefficients_exact'];assert prior['closed_ratio_rank_formula']=={'k_not_plusminus1':8,'k_plus1':6,'k_minus1':7,'other_ratio_exception_on_Omega':False}
 pins=[PRIOR,GHOST,'research/proofs/FIRST_I_DIAGONAL_PARENT_RATIO_POLYNOMIAL_PENCIL.tex','research/proofs/FIRST_I_DIAGONAL_GENERAL_PARENT_RANK_OPEN_GHOST.tex','code/first_I_diagonal_parent_uniform_ratio_resultant.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']
 out={'status':'ON_EXPLICIT_NONEMPTY_PARENT_ONLY_OPEN_EVERY_ORIGINAL_PUNIT_TARGET_AS_HAS_INTRINSIC_PARENT_RATIO_PLUS_I',
 'base':prior['base'],'fresh_exact_original_Q_circuits_and_actual_parent_only_resultant':a,
 'inherited_parent_open':prior['ratio_independent_open_Omega'],
 'new_open':'The inherited Omega,all actual circuit input denominators,and the actual indexed Sylvester30 determinant R are units. Every condition is independent of k. The same properp1009,n2,u3,A2,C7seed proves nonemptiness.',
 'exact_uniform_Q_ideal':'Over this parent coefficient ring with R inverted,and for the entire affine k-line,the ideal of the original15Q pulled back to the displayed four polynomial phases equals the ideal of all nine quadratic monomials except psi1^2. Its projective scheme is the single reduced rank<=4 ghost section[0:1:0:0].',
 'original_AS_consequence':'For every closed parent point in the new open and every k!=+-1,the four polynomial columns span the FULL original parent kernel. Hence the unique necessary ghost has originalP0,so no originalPunit targetAS exists. At k=-1,corresponding to kappa=-i,the147entireclosed theorem excludes originalPunit AS on the whole declared base. Therefore every originalPunit targetAS with parent coefficients in this open must have kappa=+i. At k=+1 the two extra original source directions from149 must be kept;no source exhaustion or AS classification there is asserted.',
 'proof_identity':'Let d0,d1 be the two actual indexed9minors of the literal originalQ coefficient matrix. The actual Sylvester30 adjugate gives U*d0+V*d1=R. Each actual9matrix adjugate gives d_j*m as an originalQ-linear combination for each of the nine monomials m. Combine them to get R*m in the originalQideal. Every Q is already in the nine-monomial ideal by the exact ghost-square-zero identities. No expanded determinants,cofactors,resultant polynomial or globally expanded Qcoefficients are asserted.',
 'bounds':{'exact_source_native_max_degrees':a['native_max_degree'],'exact_source_native_products':a['native_products'],'literal_Q_circuit_product_upper_bound':ops,'raw_source_scalar_cells':cellcount,'actual_minor_ratio_degree_bound':15,'actual_Sylvester_dimension':30,'parent_determinant_coefficient_expansion':'Not performed or claimed;only actual coefficient circuits and universal determinant identities are used.','source_limits':'native100degrees/40000bit/100000terms/1mproducts;120s meaningfulstages/600s/2GiB retained.'},
 'limits':['The parent coefficient complement of the actual resultant/source open is OPEN;no irreducible decomposition of that complement is claimed.','The entire remaining general-kappa locus,+i original-source exhaustion,parent e_d0,n0/n1,originalPzero,otherformsandcompleteAS4remainOPEN.','Dense new polynomial-source Q/P expansions stopped at100000terms and were replaced by the explicitly recorded coefficient circuits,not relabeled successful expansions.'],
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS parent-only resultant open;uniform original15Q ideal;every originalPunit AS ratio is+i','seconds',time.monotonic()-st,'literalcircuitproducts',ops,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'parent-only uniform ratio AS exclusion certificate mismatch'
