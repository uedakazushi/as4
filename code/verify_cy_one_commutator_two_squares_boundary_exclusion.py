"""Exclude the entire remaining crossed boundary curve by its generic fifth degree."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_two_squares_cross_boundary import R,normal,m
from verify_x_full22 import exact_hilbert_from_coefficients

def main():
 root=Path(__file__).resolve().parents[1];RR=R.subs(normal())
 assert all(s.denom(v)==1 or not s.denom(v).free_symbols for v in RR)
 K=s.QQ.frac_field(m)
 relations=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]!=0] for j in range(6)]
 dims,steps=exact_hilbert_from_coefficients(relations,K,5)
 assert dims==[1,4,10,20,35,57]
 assert [q['rank'] for q in steps]==[6,20,45,83]
 generic_full_rank=4**5-dims[5];assert generic_full_rank==967
 report={'status':'PASS','scope':'Every m on the sole remaining S4_11 boundary candidate curve from verifier161.',
 'coefficient_ring':'QQ[m]; entries of the fixed six-relation basis are polynomial in m.',
 'generic_field':'QQ(m)','generic_Hilbert_dimensions_through_degree5':dims,'incremental_exact_quotient_steps':steps,
 'full_degree5_relation_matrix':{'shape':[1536,1024],'generic_rank':generic_full_rank,'all_specializations_rank_upper_bound':generic_full_rank,'all_specializations_Hilbert_lower_bound':57},
 'specialization_argument':'Every 968-by-968 minor of the full polynomial degree-five relation matrix vanishes in QQ(m), hence identically in QQ[m]; no exceptional denominator value can escape the dimension bound.',
 'conclusion':'No point of the m curve has Hilbert series (1-t)^(-4). Together with verifier161 this excludes every crossed z!=0, s*t=0 stratum.',
 'limitations':['Regularity of the finite (aa,v), v!=0, open candidate chart remains unresolved.','Other projections, rank-five systems, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_two_squares_boundary_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: entire m boundary curve excluded; generic A5 dimension57 implies uniform A5>=57 by polynomial rank specialization')
if __name__=='__main__':main()
