#pragma once
#include "7191_fifteen_unit_stream_IO.hpp"
// Multiplying a whole R-vector by its common QQ/SF unit gives integer
// polynomials. Clearing the row and column separately allows column factors
// to be prepared once for every relation. No unknown numerator is inverted.
using IntegerColumn=std::map<uint64_t,Pol>;
inline IntegerColumn integer_clear_vector(const std::map<uint64_t,RatUnit>&col,const std::set<uint64_t>*support=nullptr){
 Powers minimum{};bool any=false;fmpz_t den,scale;fmpz_init(den);fmpz_init(scale);fmpz_one(den);
 for(auto&[word,a]:col)if((!support||support->count(word))&&nonzero(a)){
  if(!any){minimum=a.e;any=true;}else for(size_t i=0;i<15;i++)minimum[i]=std::min(minimum[i],a.e[i]);fmpz_lcm(den,den,fmpq_denref(a.q));
 }
 IntegerColumn out;
 for(auto&[word,a]:col)if((!support||support->count(word))&&nonzero(a)){
  Powers powers{};for(size_t i=0;i<15;i++){if(minimum[i]==std::numeric_limits<int64_t>::min())throw std::runtime_error("integer clearing exponent overflow");powers[i]=checked_add_power(a.e[i],-minimum[i]);if(powers[i]<0||powers[i]>1000000)throw std::runtime_error("integer clearing power bound");}
  Pol p=attach_nonnegative_powers(a.n,powers);fmpz_divexact(scale,den,fmpq_denref(a.q));fmpz_mul(scale,scale,fmpq_numref(a.q));fmpz_mpoly_scalar_mul_fmpz(p.p,p.p,scale,CTX);out.emplace(word,std::move(p));
 }
 fmpz_clear(den);fmpz_clear(scale);return out;
}
inline bool integer_cleared_dot_zero(const IntegerColumn&left,const IntegerColumn&right){
 Pol sum;
 for(auto&[word,a]:left){auto it=right.find(word);if(it==right.end())continue;Pol p=mul(a,it->second);fmpz_mpoly_add(sum.p,sum.p,p.p,CTX);}
 return !nz(sum);
}
