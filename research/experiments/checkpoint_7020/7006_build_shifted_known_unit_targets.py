from pathlib import Path
s=Path('work/7001_RREF_known_unit_product_span.hpp').read_text().replace('if(w.factor_index==-2){expected=parse_polynomial','if(w.factor_index<=-2){expected=parse_polynomial',1)
a=s.index(' if(!best.found)for(size_t factor=2;factor<SF.size();factor++)');b=s.index(' fmpq_mat_clear(A);fmpq_mat_clear(R);fmpz_clear(z);',a)
s=s[:a]+r'''
 if(!best.found||best.nonzero_weights>2){
  constexpr uint64_t prime=1000000007;auto modpower=[&](uint64_t a,uint64_t n){uint64_t out=1;while(n){if(n&1)out=out*a%prime;a=a*a%prime;n>>=1;}return out;};
  auto mixed=[](uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);};
  std::vector<int>pivot_row(m,-1);std::vector<std::vector<uint64_t>>modR(n,std::vector<uint64_t>(m,0));bool filter_valid=true;
  for(slong i=0;i<n;i++){slong pivot=0;while(pivot<m&&fmpq_is_zero(fmpq_mat_entry(R,i,pivot)))pivot++;if(pivot<m)pivot_row[pivot]=i;for(slong j=0;j<m;j++){auto q=fmpq_mat_entry(R,i,j);uint64_t den=fmpz_fdiv_ui(fmpq_denref(q),prime);if(!den){filter_valid=false;break;}modR[i][j]=fmpz_fdiv_ui(fmpq_numref(q),prime)*modpower(den,prime-2)%prime;}}
  std::vector<std::array<uint64_t,2>>signature(m);for(slong j=0;j<m;j++)if(pivot_row[j]<0){signature[j][0]=mixed(monomials[j]+17)%prime;signature[j][1]=mixed(monomials[j]+1000003)%prime;}
  if(filter_valid)for(slong j=0;j<m;j++)if(pivot_row[j]>=0){auto i=pivot_row[j];for(slong h=0;h<m;h++)if(pivot_row[h]<0)for(size_t seed=0;seed<2;seed++)signature[j][seed]=(signature[j][seed]+prime-modR[i][h]*signature[h][seed]%prime)%prime;}
  for(size_t factor=2;factor<SF.size();factor++){
   std::vector<std::pair<uint32_t,uint64_t>>factor_terms;ulong lead[3];fmpz_mpoly_get_term_exp_ui(lead,SF[factor].p,0,CTX);for(slong h=0;h<fmpz_mpoly_length(SF[factor].p,CTX);h++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,SF[factor].p,h,CTX);fmpz_mpoly_get_term_coeff_fmpz(z,SF[factor].p,h,CTX);factor_terms.emplace_back(ex[0]|ex[1]<<8,fmpz_fdiv_ui(z,prime));}
   std::set<uint32_t>shifts{0};for(auto mon:monomials)if((mon&255)>=lead[0]&&(mon>>8)>=lead[1])shifts.insert(((mon&255)-lead[0])|((mon>>8)-lead[1])<<8);
   for(auto shift:shifts){bool supported=true;std::array<uint64_t,2>fingerprint{};std::vector<slong>locations;for(auto[mon,co]:factor_terms){uint32_t ek=(mon&255)+(shift&255),et=(mon>>8)+(shift>>8);if(ek>255||et>255){supported=false;break;}auto at=column.find(ek|et<<8);if(at==column.end()){supported=false;break;}locations.push_back(at->second);if(filter_valid)for(size_t seed=0;seed<2;seed++)fingerprint[seed]=(fingerprint[seed]+co*signature[at->second][seed])%prime;}
    if(!supported||(filter_valid&&(fingerprint[0]||fingerprint[1])))continue;
    Pol P;for(slong h=0;h<fmpz_mpoly_length(SF[factor].p,CTX);h++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,SF[factor].p,h,CTX);ex[0]+=shift&255;ex[1]+=shift>>8;fmpz_mpoly_get_term_coeff_fmpz(z,SF[factor].p,h,CTX);fmpz_mpoly_set_coeff_fmpz_ui(P.p,z,ex,CTX);}
    fmpq_mat_t residual,provenance;fmpq_mat_init(residual,1,m);fmpq_mat_init(provenance,1,n);for(slong h=0;h<fmpz_mpoly_length(P.p,CTX);h++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,P.p,h,CTX);fmpz_mpoly_get_term_coeff_fmpz(z,P.p,h,CTX);fmpq_set_fmpz(fmpq_mat_entry(residual,0,column.at(ex[0]|ex[1]<<8)),z);}
    fmpq_t c,tmp;fmpq_init(c);fmpq_init(tmp);for(slong i=0;i<n;i++){slong pivot=0;while(pivot<m&&fmpq_is_zero(fmpq_mat_entry(R,i,pivot)))pivot++;if(pivot==m)continue;fmpq_div(c,fmpq_mat_entry(residual,0,pivot),fmpq_mat_entry(R,i,pivot));if(fmpq_is_zero(c))continue;for(slong j=0;j<m;j++){fmpq_mul(tmp,c,fmpq_mat_entry(R,i,j));fmpq_sub(fmpq_mat_entry(residual,0,j),fmpq_mat_entry(residual,0,j),tmp);}for(slong j=0;j<n;j++){fmpq_mul(tmp,c,fmpq_mat_entry(R,i,m+j));fmpq_add(fmpq_mat_entry(provenance,0,j),fmpq_mat_entry(provenance,0,j),tmp);}}
    if(fmpq_mat_is_zero(residual)){RowMonomialWitness w;w.found=true;w.factor_index=shift?-3:int(factor);w.monomial=0;w.coefficients.resize(n);w.source_weights.resize(n);RatUnit target=from_polynomial(P);if(!known_unit(target))throw std::runtime_error("shifted declared factor target not known unit");if(shift){RatUnit raw;raw.n=P;w.target_unit_polynomial=numerator_string(raw);}
     for(slong j=0;j<n;j++)if(!fmpq_is_zero(fmpq_mat_entry(provenance,0,j))){RatUnit c;c.n=parse_polynomial("1");fmpq_set(c.q,fmpq_mat_entry(provenance,0,j));w.coefficients[j]=c;RatUnit u=entries[j].value;u.n=parse_polynomial("1");w.source_weights[j]=divide_by_known_unit(divide_by_known_unit(c,u),target);w.nonzero_weights++;w.negative_entry_index=j;}
     if(!best.found||w.nonzero_weights<best.nonzero_weights)best=std::move(w);
    }fmpq_clear(c);fmpq_clear(tmp);fmpq_mat_clear(residual);fmpq_mat_clear(provenance);
   }
  }
 }
''' +s[b:]
s=s.replace('<<",\\\"QQ_target_polynomial\\\":\\\""','<<",\\\"QQ_target_is_shifted_known_factor\\\":"<<(w.factor_index==-3?"true":"false")<<",\\\"QQ_target_polynomial\\\":\\\""',1)
s=s.replace('struct RowEntry{','inline thread_local uint64_t unit_shift_modular_rejections=0,unit_shift_exact_checks_after_zero=0,unit_shift_admissibility_fallbacks=0;\nstruct RowEntry{',1)
s=s.replace('  for(size_t factor=2;factor<SF.size();factor++){','  if(!filter_valid)unit_shift_admissibility_fallbacks++;\n  for(size_t factor=2;factor<SF.size();factor++){',1)
s=s.replace('if(!supported||(filter_valid&&(fingerprint[0]||fingerprint[1])))continue;','if(!supported)continue;if(filter_valid&&(fingerprint[0]||fingerprint[1])){unit_shift_modular_rejections++;continue;}if(filter_valid)unit_shift_exact_checks_after_zero++;',1)
Path('work/7006_shifted_known_unit_target_span.hpp').write_text(s)
s=Path('work/7001_RREF_unit_product_completion_prefix.cpp').read_text().replace('#include "7001_RREF_known_unit_product_span.hpp"','#include "7006_shifted_known_unit_target_span.hpp"');Path('work/7006_shifted_known_unit_completion_prefix.cpp').write_text(s)
