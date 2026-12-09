#pragma once
inline uint64_t division_rows=0,division_pool_common_nonunit=0,division_trials=0,division_hits=0;
inline RowMonomialWitness bounded_polynomial_division_completion(const std::vector<RowEntry>&small,const std::vector<RowEntry>&large,std::vector<RowEntry>&used){
 RowMonomialWitness none;if(small.empty())return none;division_rows++;Pol gcd=small[0].value.n;for(size_t i=1;i<small.size()&&fmpz_mpoly_total_degree_si(gcd.p,CTX)>0;i++){Pol next;if(!fmpz_mpoly_gcd(next.p,gcd.p,small[i].value.n.p,CTX))throw std::runtime_error("diagnostic pool gcd failed");gcd=std::move(next);}if(!known_unit(from_polynomial(gcd)))division_pool_common_nonunit++;
 for(auto&b:large){std::vector<RowEntry>divisors;for(auto&a:small)if(a.key!=b.key&&fmpz_mpoly_length(a.value.n.p,CTX)<=fmpz_mpoly_length(b.value.n.p,CTX)){divisors.push_back(a);if(divisors.size()==4)break;}size_t n=divisors.size();Pol remainder=b.value.n;std::vector<Pol>quotients;
  for(size_t i=0;i<n;i++){Pol q,r;fmpz_mpoly_divrem(q.p,r.p,remainder.p,divisors[i].value.n.p,CTX);quotients.push_back(std::move(q));remainder=std::move(r);division_trials++;if(!nz(remainder))break;RatUnit U=from_polynomial(remainder);if(!known_unit(U))continue;
   Pol check=b.value.n;for(size_t j=0;j<quotients.size();j++){Pol product;fmpz_mpoly_mul(product.p,quotients[j].p,divisors[j].value.n.p,CTX);fmpz_mpoly_sub(check.p,check.p,product.p,CTX);}fmpz_mpoly_sub(check.p,check.p,remainder.p,CTX);if(nz(check))throw std::runtime_error("actual polynomial division independent integer identity failed");Pol bad=check;fmpz_mpoly_add_ui(bad.p,bad.p,1,CTX);if(!nz(bad))throw std::runtime_error("actual divided numerator plusone accepted");
   used.assign(divisors.begin(),divisors.begin()+i+1);used.push_back(b);RowMonomialWitness w;w.found=true;w.factor_index=-10;w.monomial=0;w.source_weights.resize(used.size());w.coefficients.resize(used.size());RatUnit total;
   for(size_t j=0;j<used.size();j++){RatUnit u=used[j].value;fmpz_mpoly_one(u.n.p,CTX);RatUnit numerator=j==used.size()-1?rational_constant("1"):negate(from_polynomial(quotients[j]));w.source_weights[j]=divide_by_known_unit(numerator,multiply(u,U));w.coefficients[j]=w.source_weights[j];if(nonzero(w.source_weights[j])){w.nonzero_weights++;w.negative_entry_index=j;total=add_or_subtract(total,multiply(w.source_weights[j],used[j].value),false);}}
   if(!known_unit(w.source_weights.back())||!same_canonical(total,rational_constant("1")))throw std::runtime_error("division actual weighted row or destination unit failed");division_hits++;return w;
  }
 }
 return none;
}
