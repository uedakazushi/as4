#pragma once
#include "7191_fifteen_unit_stream_IO.hpp"
inline RatUnit sum_coefficient_domain_terms_once(const std::vector<RatUnit>&terms){
 RatUnit out;Powers minimum{};bool any=false;
 for(auto&a:terms)if(nonzero(a)){if(!any){minimum=a.e;any=true;}else for(size_t i=0;i<15;i++)minimum[i]=std::min(minimum[i],a.e[i]);}
 if(!any)return out;
 fmpz_t K,z;fmpz_init(K);fmpz_init(z);fmpz_one(K);
 for(auto&a:terms)if(nonzero(a))fmpz_lcm(K,K,fmpq_denref(a.q));
 for(auto&a:terms)if(nonzero(a)){
  Powers e{};for(size_t i=0;i<15;i++){if(minimum[i]==std::numeric_limits<int64_t>::min())throw std::runtime_error("power difference overflow");e[i]=checked_add_power(a.e[i],-minimum[i]);}
  Pol p=attach_nonnegative_powers(a.n,e);fmpz_divexact(z,K,fmpq_denref(a.q));fmpz_mul(z,z,fmpq_numref(a.q));fmpz_mpoly_scalar_mul_fmpz(p.p,p.p,z,CTX);fmpz_mpoly_add(out.n.p,out.n.p,p.p,CTX);
 }
 out.e=minimum;fmpz_one(fmpq_numref(out.q));fmpz_set(fmpq_denref(out.q),K);fmpq_canonicalise(out.q);fmpz_clear(K);fmpz_clear(z);normalize(out);return out;
}
