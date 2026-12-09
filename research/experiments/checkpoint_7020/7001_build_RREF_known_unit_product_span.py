from pathlib import Path
s=Path('work/6927_known_factor_QQ_row_span.hpp').read_text().replace('int factor_index=-1;uint32_t monomial=0;','int factor_index=-1;std::string target_unit_polynomial;uint32_t monomial=0;',1)
s=s.replace('if(w.factor_index>=0){expected=SF.at(w.factor_index);','if(w.factor_index==-2){expected=parse_polynomial(w.target_unit_polynomial.c_str());fmpz_mpoly_scalar_mul_fmpz(expected.p,expected.p,K,CTX);}else if(w.factor_index>=0){expected=SF.at(w.factor_index);',1)
a=s.index(' if(!best.found)for(size_t factor=2;factor<SF.size();factor++)')
s=s[:a]+r'''
 // A rational row-space basis can itself contain products of declared units,
 // even when it contains no single monomial or individual declared factor.
 for(slong i=0;i<n;i++){
  slong support=0;fmpz_t K,cscale;fmpz_init(K);fmpz_one(K);fmpz_init(cscale);
  for(slong j=0;j<m;j++)if(!fmpq_is_zero(fmpq_mat_entry(R,i,j))){support++;fmpz_lcm(K,K,fmpq_denref(fmpq_mat_entry(R,i,j)));}
  if(support<=1){fmpz_clear(K);fmpz_clear(cscale);continue;}Pol P;
  for(slong j=0;j<m;j++)if(!fmpq_is_zero(fmpq_mat_entry(R,i,j))){fmpz_divexact(cscale,K,fmpq_denref(fmpq_mat_entry(R,i,j)));fmpz_mul(cscale,cscale,fmpq_numref(fmpq_mat_entry(R,i,j)));ulong ex[3]={monomials[j]&255,monomials[j]>>8,0};fmpz_mpoly_set_coeff_fmpz_ui(P.p,cscale,ex,CTX);}
  RatUnit target=from_polynomial(P);if(!known_unit(target)){fmpz_clear(K);fmpz_clear(cscale);continue;}
  RowMonomialWitness w;w.found=true;w.factor_index=-2;w.monomial=0;RatUnit raw;raw.n=P;w.target_unit_polynomial=numerator_string(raw);w.coefficients.resize(n);w.source_weights.resize(n);
  for(slong j=0;j<n;j++)if(!fmpq_is_zero(fmpq_mat_entry(R,i,m+j))){RatUnit c;c.n=parse_polynomial("1");fmpq_set_fmpz(c.q,K);fmpq_mul(c.q,c.q,fmpq_mat_entry(R,i,m+j));w.coefficients[j]=c;RatUnit u=entries[j].value;u.n=parse_polynomial("1");w.source_weights[j]=divide_by_known_unit(divide_by_known_unit(c,u),target);if(!known_unit(w.source_weights[j]))throw std::runtime_error("RREF unit-product source weight not a known unit");w.nonzero_weights++;w.negative_entry_index=j;}
  if(!best.found||w.nonzero_weights<best.nonzero_weights)best=std::move(w);fmpz_clear(K);fmpz_clear(cscale);
 }
''' +s[a:]
s=s.replace('<<(w.factor_index>=0?"true":"false")','<<(w.factor_index!=-1?"true":"false")',1)
s=s.replace('<<",\\\"nonzero_weights\\\":"<<w.nonzero_weights','<<",\\\"QQ_target_is_RREF_known_unit_product\\\":"<<(w.factor_index==-2?"true":"false")<<",\\\"QQ_target_polynomial\\\":\\\""<<w.target_unit_polynomial<<"\\\",\\\"nonzero_weights\\\":"<<w.nonzero_weights',1)
Path('work/7001_RREF_known_unit_product_span.hpp').write_text(s)
s=Path('work/6972_row_projected_literal_completion_prefix.cpp').read_text().replace('#include "6927_known_factor_QQ_row_span.hpp"','#include "7001_RREF_known_unit_product_span.hpp"');Path('work/7001_RREF_unit_product_completion_prefix.cpp').write_text(s)
