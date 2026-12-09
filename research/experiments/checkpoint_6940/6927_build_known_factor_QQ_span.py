from pathlib import Path
s=Path('work/6798_thirteen_unit_QQ_row_span.hpp').read_text().replace('bool found=false;uint32_t monomial=0;','bool found=false;int factor_index=-1;uint32_t monomial=0;',1)
s=s.replace('fmpz_mpoly_set_coeff_fmpz_ui(expected.p,K,ex,CTX);bool pass=', 'if(w.factor_index>=0){expected=SF.at(w.factor_index);fmpz_mpoly_scalar_mul_fmpz(expected.p,expected.p,K,CTX);}else fmpz_mpoly_set_coeff_fmpz_ui(expected.p,K,ex,CTX);bool pass=',1)
a=s.index(' fmpq_mat_clear(A);fmpq_mat_clear(R);fmpz_clear(z);')
s=s[:a]+r'''
 if(!best.found)for(size_t factor=2;factor<SF.size();factor++){
  fmpq_mat_t residual,provenance;fmpq_mat_init(residual,1,m);fmpq_mat_init(provenance,1,n);bool supported=true;
  for(slong h=0;h<fmpz_mpoly_length(SF[factor].p,CTX);h++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,SF[factor].p,h,CTX);uint32_t packed=e[0]|e[1]<<8;auto it=column.find(packed);if(it==column.end()){supported=false;break;}fmpz_mpoly_get_term_coeff_fmpz(z,SF[factor].p,h,CTX);fmpq_set_fmpz(fmpq_mat_entry(residual,0,it->second),z);}
  if(supported){fmpq_t c,tmp;fmpq_init(c);fmpq_init(tmp);for(slong i=0;i<n;i++){slong pivot=0;while(pivot<m&&fmpq_is_zero(fmpq_mat_entry(R,i,pivot)))pivot++;if(pivot==m)continue;fmpq_div(c,fmpq_mat_entry(residual,0,pivot),fmpq_mat_entry(R,i,pivot));if(fmpq_is_zero(c))continue;for(slong j=0;j<m;j++){fmpq_mul(tmp,c,fmpq_mat_entry(R,i,j));fmpq_sub(fmpq_mat_entry(residual,0,j),fmpq_mat_entry(residual,0,j),tmp);}for(slong j=0;j<n;j++){fmpq_mul(tmp,c,fmpq_mat_entry(R,i,m+j));fmpq_add(fmpq_mat_entry(provenance,0,j),fmpq_mat_entry(provenance,0,j),tmp);}}
   if(fmpq_mat_is_zero(residual)){RowMonomialWitness w;w.found=true;w.factor_index=factor;w.monomial=0;w.coefficients.resize(n);w.source_weights.resize(n);RatUnit target=from_polynomial(SF[factor]);if(!known_unit(target))throw std::runtime_error("declared known factor not unit");
    for(slong j=0;j<n;j++)if(!fmpq_is_zero(fmpq_mat_entry(provenance,0,j))){RatUnit c;c.n=parse_polynomial("1");fmpq_set(c.q,fmpq_mat_entry(provenance,0,j));w.coefficients[j]=c;RatUnit u=entries[j].value;u.n=parse_polynomial("1");w.source_weights[j]=divide_by_known_unit(divide_by_known_unit(c,u),target);w.nonzero_weights++;w.negative_entry_index=j;}
    if(!best.found||std::make_pair(w.nonzero_weights,w.factor_index)<std::make_pair(best.nonzero_weights,best.factor_index))best=std::move(w);
   }fmpq_clear(c);fmpq_clear(tmp);
  }fmpq_mat_clear(residual);fmpq_mat_clear(provenance);
 }
''' +s[a:]
s=s.replace('<<",\\\"nonzero_weights\\\":"<<w.nonzero_weights','<<",\\\"QQ_target_known_factor_index\\\":"<<w.factor_index<<",\\\"QQ_target_is_known_factor_and_source_weights_divided_by_it\\\":"<<(w.factor_index>=0?"true":"false")<<",\\\"nonzero_weights\\\":"<<w.nonzero_weights',1)
Path('work/6927_known_factor_QQ_row_span.hpp').write_text(s)
# Preserve old native engine; new source differs only in the bounded QQ completion helper.
s=Path('work/6798_thirteen_known_unit_completion_prefix.cpp').read_text().replace('#include "6798_thirteen_unit_QQ_row_span.hpp"','#include "6927_known_factor_QQ_row_span.hpp"')
Path('work/6927_known_factor_completion_prefix.cpp').write_text(s)
