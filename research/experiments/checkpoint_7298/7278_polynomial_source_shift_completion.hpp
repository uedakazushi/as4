#pragma once

inline RowMonomialWitness exact_polynomial_virtual_source_span(const std::vector<RowEntry>&entries){
 RowMonomialWitness best;if(entries.empty())return best;auto monomials=numerator_monomials(entries);slong n=entries.size(),m=monomials.size();std::map<uint32_t,slong>column;for(slong j=0;j<m;j++)column[monomials[j]]=j;
 fmpq_mat_t A,R;fmpq_mat_init(A,n,m+n);fmpq_mat_init(R,n,m+n);fmpz_t z;fmpz_init(z);
 for(slong i=0;i<n;i++){auto&p=entries[i].value.n;for(slong h=0;h<fmpz_mpoly_length(p.p,CTX);h++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,p.p,h,CTX);fmpz_mpoly_get_term_coeff_fmpz(z,p.p,h,CTX);fmpq_set_fmpz(fmpq_mat_entry(A,i,column.at(e[0]|e[1]<<8)),z);}fmpq_one(fmpq_mat_entry(A,i,m+i));}
 slong rank=fmpq_mat_rref(R,A);if(rank!=n)throw std::runtime_error("augmented QQ row provenance lost rank");
 for(slong i=0;i<n;i++){
  slong where=-1,count=0;for(slong j=0;j<m;j++)if(!fmpq_is_zero(fmpq_mat_entry(R,i,j))){where=j;count++;}if(count!=1)continue;RowMonomialWitness w;w.found=true;w.monomial=monomials[where];w.coefficients.resize(n);w.source_weights.resize(n);
  for(slong j=0;j<n;j++){if(fmpq_is_zero(fmpq_mat_entry(R,i,m+j)))continue;RatUnit c;fmpz_mpoly_one(c.n.p,CTX);fmpq_div(c.q,fmpq_mat_entry(R,i,m+j),fmpq_mat_entry(R,i,where));w.coefficients[j]=c;RatUnit unit=entries[j].value;fmpz_mpoly_one(unit.n.p,CTX);w.source_weights[j]=divide_by_known_unit(c,unit);w.nonzero_weights++;w.negative_entry_index=j;}
  if(!best.found||std::make_pair(w.nonzero_weights,w.monomial)<std::make_pair(best.nonzero_weights,best.monomial))best=std::move(w);
 }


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

 if(!best.found||best.nonzero_weights>2){
  constexpr uint64_t prime=1000000007;auto modpower=[&](uint64_t a,uint64_t n){uint64_t out=1;while(n){if(n&1)out=out*a%prime;a=a*a%prime;n>>=1;}return out;};
  auto mixed=[](uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);};
  std::vector<int>pivot_row(m,-1);std::vector<std::vector<uint64_t>>modR(n,std::vector<uint64_t>(m,0));bool filter_valid=true;
  for(slong i=0;i<n;i++){slong pivot=0;while(pivot<m&&fmpq_is_zero(fmpq_mat_entry(R,i,pivot)))pivot++;if(pivot<m)pivot_row[pivot]=i;for(slong j=0;j<m;j++){auto q=fmpq_mat_entry(R,i,j);uint64_t den=fmpz_fdiv_ui(fmpq_denref(q),prime);if(!den){filter_valid=false;break;}modR[i][j]=fmpz_fdiv_ui(fmpq_numref(q),prime)*modpower(den,prime-2)%prime;}}
  std::vector<std::array<uint64_t,2>>signature(m);for(slong j=0;j<m;j++)if(pivot_row[j]<0){signature[j][0]=mixed(monomials[j]+17)%prime;signature[j][1]=mixed(monomials[j]+1000003)%prime;}
  if(filter_valid)for(slong j=0;j<m;j++)if(pivot_row[j]>=0){auto i=pivot_row[j];for(slong h=0;h<m;h++)if(pivot_row[h]<0)for(size_t seed=0;seed<2;seed++)signature[j][seed]=(signature[j][seed]+prime-modR[i][h]*signature[h][seed]%prime)%prime;}
  if(!filter_valid)unit_shift_admissibility_fallbacks++;
  std::vector<Pol>targets;for(size_t a=2;a<SF.size();a++){targets.push_back(SF[a]);for(size_t b=a;b<SF.size();b++){Pol p;fmpz_mpoly_mul(p.p,SF[a].p,SF[b].p,CTX);targets.push_back(std::move(p));}}
  for(size_t factor=0;factor<targets.size();factor++){
   std::vector<std::pair<uint32_t,uint64_t>>factor_terms;ulong lead[3];fmpz_mpoly_get_term_exp_ui(lead,targets[factor].p,0,CTX);for(slong h=0;h<fmpz_mpoly_length(targets[factor].p,CTX);h++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,targets[factor].p,h,CTX);fmpz_mpoly_get_term_coeff_fmpz(z,targets[factor].p,h,CTX);factor_terms.emplace_back(ex[0]|ex[1]<<8,fmpz_fdiv_ui(z,prime));}
   std::set<uint32_t>shifts{0};for(auto mon:monomials)if((mon&255)>=lead[0]&&(mon>>8)>=lead[1])shifts.insert(((mon&255)-lead[0])|((mon>>8)-lead[1])<<8);
   for(auto shift:shifts){bool supported=true;std::array<uint64_t,2>fingerprint{};std::vector<slong>locations;for(auto[mon,co]:factor_terms){uint32_t ek=(mon&255)+(shift&255),et=(mon>>8)+(shift>>8);if(ek>255||et>255){supported=false;break;}auto at=column.find(ek|et<<8);if(at==column.end()){supported=false;break;}locations.push_back(at->second);if(filter_valid)for(size_t seed=0;seed<2;seed++)fingerprint[seed]=(fingerprint[seed]+co*signature[at->second][seed])%prime;}
    if(!supported)continue;if(filter_valid&&(fingerprint[0]||fingerprint[1])){unit_shift_modular_rejections++;continue;}if(filter_valid)unit_shift_exact_checks_after_zero++;
    Pol P;for(slong h=0;h<fmpz_mpoly_length(targets[factor].p,CTX);h++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,targets[factor].p,h,CTX);ex[0]+=shift&255;ex[1]+=shift>>8;fmpz_mpoly_get_term_coeff_fmpz(z,targets[factor].p,h,CTX);fmpz_mpoly_set_coeff_fmpz_ui(P.p,z,ex,CTX);}
    fmpq_mat_t residual,provenance;fmpq_mat_init(residual,1,m);fmpq_mat_init(provenance,1,n);for(slong h=0;h<fmpz_mpoly_length(P.p,CTX);h++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,P.p,h,CTX);fmpz_mpoly_get_term_coeff_fmpz(z,P.p,h,CTX);fmpq_set_fmpz(fmpq_mat_entry(residual,0,column.at(ex[0]|ex[1]<<8)),z);}
    fmpq_t c,tmp;fmpq_init(c);fmpq_init(tmp);for(slong i=0;i<n;i++){slong pivot=0;while(pivot<m&&fmpq_is_zero(fmpq_mat_entry(R,i,pivot)))pivot++;if(pivot==m)continue;fmpq_div(c,fmpq_mat_entry(residual,0,pivot),fmpq_mat_entry(R,i,pivot));if(fmpq_is_zero(c))continue;for(slong j=0;j<m;j++){fmpq_mul(tmp,c,fmpq_mat_entry(R,i,j));fmpq_sub(fmpq_mat_entry(residual,0,j),fmpq_mat_entry(residual,0,j),tmp);}for(slong j=0;j<n;j++){fmpq_mul(tmp,c,fmpq_mat_entry(R,i,m+j));fmpq_add(fmpq_mat_entry(provenance,0,j),fmpq_mat_entry(provenance,0,j),tmp);}}
    if(fmpq_mat_is_zero(residual)){RowMonomialWitness w;w.found=true;w.factor_index=-3;w.monomial=0;w.coefficients.resize(n);w.source_weights.resize(n);RatUnit target=from_polynomial(P);if(!known_unit(target))throw std::runtime_error("shifted declared factor target not known unit");{RatUnit raw;raw.n=P;w.target_unit_polynomial=numerator_string(raw);}
     for(slong j=0;j<n;j++)if(!fmpq_is_zero(fmpq_mat_entry(provenance,0,j))){RatUnit c;c.n=parse_polynomial("1");fmpq_set(c.q,fmpq_mat_entry(provenance,0,j));w.coefficients[j]=c;RatUnit u=entries[j].value;u.n=parse_polynomial("1");w.source_weights[j]=divide_by_known_unit(divide_by_known_unit(c,u),target);w.nonzero_weights++;w.negative_entry_index=j;}
     if(!best.found||w.nonzero_weights<best.nonzero_weights)best=std::move(w);
    }fmpq_clear(c);fmpq_clear(tmp);fmpq_mat_clear(residual);fmpq_mat_clear(provenance);
   }
  }
 }
 fmpq_mat_clear(A);fmpq_mat_clear(R);fmpz_clear(z);
 if(best.found){
  if(!independent_cleared_row_identity(entries,best))throw std::runtime_error("QQ row witness fails independent ZZ polynomial identity");if(independent_cleared_row_identity(entries,best,true))throw std::runtime_error("real changed numerator coefficient accepted");
  RatUnit sum;for(size_t i=0;i<entries.size();i++)if(nonzero(best.source_weights[i])){if(!known_unit(best.source_weights[i]))throw std::runtime_error("source column weight is not known unit");sum=add_or_subtract(sum,multiply(best.source_weights[i],entries[i].value),false);}
  Pol monomial;fmpz_t onez;fmpz_init(onez);fmpz_one(onez);ulong e[3]={best.monomial&255,best.monomial>>8,0};fmpz_mpoly_set_coeff_fmpz_ui(monomial.p,onez,e,CTX);fmpz_clear(onez);if(!same_canonical(sum,from_polynomial(monomial)))throw std::runtime_error("actual weighted row does not equal monomial unit");
 }
 return best;
}

// Virtual monomial multiples are only search columns. Their weights are summed
// for each original source before the replacement determinant is tested.
inline RowMonomialWitness bounded_polynomial_source_shift(const std::vector<RowEntry>&entries){
 RowMonomialWitness none;if(entries.size()>32)return none;std::vector<RowEntry>v;std::vector<size_t>origin;std::vector<RatUnit>shifts;
 for(size_t i=0;i<entries.size();i++)for(const char*text:{"1","k","tau"}){auto m=from_polynomial(parse_polynomial(text));RowEntry e=entries[i];fmpz_mpoly_mul(e.value.n.p,e.value.n.p,parse_polynomial(text).p,CTX);v.push_back(std::move(e));origin.push_back(i);shifts.push_back(std::move(m));}
 if(numerator_monomials(v).size()>512)return none;auto w=exact_polynomial_virtual_source_span(v);if(!w.found)return none;RowMonomialWitness out=w;out.source_weights.assign(entries.size(),RatUnit());out.coefficients.assign(entries.size(),RatUnit());
 for(size_t i=0;i<v.size();i++)if(nonzero(w.source_weights[i]))out.source_weights[origin[i]]=add_or_subtract(out.source_weights[origin[i]],multiply(w.source_weights[i],shifts[i]),false);
 out.nonzero_weights=0;bool determinant=false;std::vector<RatUnit>terms;RatUnit sum;
 for(size_t i=0;i<entries.size();i++)if(nonzero(out.source_weights[i])){out.nonzero_weights++;out.coefficients[i]=out.source_weights[i];out.negative_entry_index=i;determinant=determinant||known_unit(out.source_weights[i]);sum=add_or_subtract(sum,multiply(out.source_weights[i],entries[i].value),false);}
 if(!determinant)return none;Pol mon;fmpz_t one;fmpz_init(one);fmpz_one(one);ulong ex[3]={out.monomial&255,out.monomial>>8,0};fmpz_mpoly_set_coeff_fmpz_ui(mon.p,one,ex,CTX);fmpz_clear(one);if(!same_canonical(sum,from_polynomial(mon)))throw std::runtime_error("aggregated polynomial source shift identity failed");return out;
}
inline std::string polynomial_completion_witness_json(uint64_t word,const std::vector<RowEntry>&entries,const RowMonomialWitness&w){std::ostringstream out;out<<"{\"word_row\":"<<word<<",\"target_parameter_monomial_packed\":"<<w.monomial<<",\"nonzero_aggregated_source_weights\":"<<w.nonzero_weights<<",\"aggregated_actual_row_identity_verified\":true,\"weights\":[";bool first=true;for(size_t i=0;i<entries.size();i++)if(nonzero(w.source_weights[i])){if(!first)out<<",";first=false;out<<"{\"source_key\":"<<entries[i].key<<",\"q\":\""<<unit_qq_string(w.source_weights[i])<<"\",\"unknown_numerator\":\""<<numerator_string(w.source_weights[i])<<"\",\"known_unit\":"<<(known_unit(w.source_weights[i])?"true":"false")<<",\"powers\":[";for(size_t j=0;j<SF.size();j++)out<<(j?",":"")<<w.source_weights[i].e[j];out<<"]}";}out<<"]}";return out.str();}
