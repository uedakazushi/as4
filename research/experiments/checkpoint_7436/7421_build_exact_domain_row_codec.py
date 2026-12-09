from pathlib import Path
s=Path('work/7210_R15_literal_unit_row_IO.hpp').read_text().replace('UnitRowRelation','DomainRowRelation').replace('load_unit_relations','load_domain_relations').replace('!known_unit(r.ell[r.drop])','!nonzero(r.ell[r.drop])').replace('rowdrop coefficient mustbe a knownunit inthisengine','coefficient-domain rowdrop coefficient mustbe nonzero')
s+=r'''
// Exact division inside QQ[k,tau,S15^-1], never adjoining an unknown inverse.
// normalize() makes both unknown numerators primitive and coprime to S15.
// Gauss lemma then reduces divisibility in this localization to ZZ[k,tau].
inline RatUnit divide_exact_in_coefficient_domain(const RatUnit&a,const RatUnit&b){
 if(!nonzero(b))throw std::runtime_error("ZERO_DOMAIN_DIVISOR");
 RatUnit c;if(!nonzero(a))return c;
 Pol quotient;if(!fmpz_mpoly_divides(quotient.p,a.n.p,b.n.p,CTX))throw std::runtime_error("UNKNOWN_NUMERATOR_NONEXACT_POLYNOMIAL_DIVISION_REJECTED");
 c.n=std::move(quotient);fmpq_div(c.q,a.q,b.q);
 for(size_t i=0;i<SF.size();i++){if(b.e[i]==std::numeric_limits<int64_t>::min())throw std::runtime_error("unit exponent overflow");c.e[i]=checked_add_power(a.e[i],-b.e[i]);}
 normalize(c);return c;
}
'''
Path('work/7421_R15_literal_domain_row_IO.hpp').write_text(s)
s=Path('work/7382_strict_unit_row_projection.cpp').read_text().replace('7210_R15_literal_unit_row_IO.hpp','7421_R15_literal_domain_row_IO.hpp').replace('load_unit_relations','load_domain_relations').replace('INDEPENDENT_UNIT_ROW_PROJECTION','COEFFICIENT_DOMAIN_ROW_PROJECTION').replace('Exact all-source all-target independent unit row relations only, unchanged retained coefficients. No newGaussianpivot and3targetsremainnonzero. Notglobalnecessity/fullclassification.','Exact coefficient-domain row projection; uniform R-module membership equivalence only. Positive witnesses specialize to all allowed closed values. No fiberwise converse at zeros of a nonunit. Unknown factors are not units. No classification claim.')
Path('work/7421_strict_domain_row_projection.cpp').write_text(s)
s=Path('work/7382_strict_inverse_unit_row_projection.cpp').read_text().replace('7210_R15_literal_unit_row_IO.hpp','7421_R15_literal_domain_row_IO.hpp').replace('load_unit_relations','load_domain_relations').replace('divide_by_known_unit','divide_exact_in_coefficient_domain').replace('STRICT_INPUT_CHILD_RAW_SHA_PARENT_BYTE_STREAM','STRICT_INPUT_CHILD_RAW_SHA_EXACT_DOMAIN_DIVISION_PARENT_BYTE_STREAM').replace('no_unknown_inverse','unknown_factors_not_declared_units')
Path('work/7421_strict_exact_domain_row_inverse.cpp').write_text(s)
