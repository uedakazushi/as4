#pragma once
// WORK ONLY. Exact QQ[k,tau,SF^-1] coefficients, with no unknown inversion.
#define main old_expanded_unit_prefix_main_not_called
#include "6691_global_nine_known_AS_unit_prefix.cpp"
#undef main
#include <array>
#include <map>
#include <limits>
using Powers=std::array<int64_t,9>;
static std::map<std::pair<size_t,uint64_t>,Pol> power_cache;
inline void initialize_known_unit_context(){
 fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);const char*names[3]={"k","tau","unused"};
 for(auto&text:SN){Pol p;if(fmpz_mpoly_set_str_pretty(p.p,text.c_str(),names,CTX))throw std::runtime_error("known factor parse");SF.push_back(std::move(p));}
 if(SF.size()!=9)throw std::runtime_error("expected nine factors");
}
inline const Pol&sfpower(size_t i,uint64_t e){
 auto key=std::make_pair(i,e);auto it=power_cache.find(key);if(it!=power_cache.end())return it->second;
 Pol p;fmpz_mpoly_pow_ui(p.p,SF.at(i).p,e,CTX);return power_cache.emplace(key,std::move(p)).first->second;
}
struct RatUnit{
 Pol n;fmpq_t q;Powers e{};
 RatUnit(){fmpq_init(q);fmpq_one(q);}
 RatUnit(const RatUnit&a):n(a.n),e(a.e){fmpq_init(q);fmpq_set(q,a.q);}
 RatUnit(RatUnit&&a)noexcept:n(std::move(a.n)),e(a.e){fmpq_init(q);fmpq_swap(q,a.q);}
 RatUnit&operator=(const RatUnit&a){if(this!=&a){n=a.n;e=a.e;fmpq_set(q,a.q);}return *this;}
 RatUnit&operator=(RatUnit&&a)noexcept{if(this!=&a){n=std::move(a.n);e=a.e;fmpq_swap(q,a.q);}return *this;}
 ~RatUnit(){fmpq_clear(q);}
};
inline bool nonzero(const RatUnit&a){return nz(a.n);}
inline bool known_unit(const RatUnit&a){return fmpz_mpoly_is_one(a.n.p,CTX)&&!fmpq_is_zero(a.q);}
inline int64_t checked_add_power(int64_t a,int64_t b){
 if((b>0&&a>std::numeric_limits<int64_t>::max()-b)||(b<0&&a<std::numeric_limits<int64_t>::min()-b))throw std::runtime_error("unit exponent overflow");return a+b;
}
inline void normalize(RatUnit&a){
 if(!nz(a.n)||fmpq_is_zero(a.q)){fmpz_mpoly_zero(a.n.p,CTX);fmpq_one(a.q);a.e.fill(0);return;}
 Pol content;fmpz_mpoly_term_content(content.p,a.n.p,CTX);ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,content.p,0,CTX);if(ex[2])throw std::runtime_error("third coefficient variable used");
 a.e[0]=checked_add_power(a.e[0],ex[0]);a.e[1]=checked_add_power(a.e[1],ex[1]);fmpz_t z;fmpz_init(z);fmpz_mpoly_get_term_coeff_fmpz(z,content.p,0,CTX);fmpq_mul_fmpz(a.q,a.q,z);a.n=divexact(a.n,content);
 for(size_t i=2;i<SF.size();i++){
  while(!fmpz_mpoly_is_fmpz(a.n.p,CTX)){Pol next;if(!fmpz_mpoly_divides(next.p,a.n.p,SF[i].p,CTX))break;a.n=std::move(next);a.e[i]=checked_add_power(a.e[i],1);}
 }
 fmpz_mpoly_get_term_coeff_fmpz(z,a.n.p,0,CTX);if(fmpz_sgn(z)<0){fmpz_mpoly_neg(a.n.p,a.n.p,CTX);fmpq_neg(a.q,a.q);}fmpz_clear(z);
}
inline RatUnit from_polynomial(const Pol&p){RatUnit a;a.n=p;normalize(a);return a;}
inline RatUnit rational_constant(const char*text){RatUnit a;fmpz_mpoly_one(a.n.p,CTX);if(fmpq_set_str(a.q,text,10))throw std::runtime_error("QQ scalar parse");fmpq_canonicalise(a.q);normalize(a);return a;}
inline RatUnit negate(const RatUnit&a){RatUnit c=a;fmpq_neg(c.q,c.q);return c;}
inline RatUnit multiply(const RatUnit&a,const RatUnit&b){
 RatUnit c;if(!nonzero(a)||!nonzero(b))return c;c.n=mul(a.n,b.n);fmpq_mul(c.q,a.q,b.q);for(size_t i=0;i<9;i++)c.e[i]=checked_add_power(a.e[i],b.e[i]);
 // All SF_i are pairwise nonassociate primitive primes; unknown primitive
 // numerators stay coprime to them under multiplication (Gauss lemma).
 return c;
}
inline RatUnit divide_by_known_unit(const RatUnit&a,const RatUnit&b){
 if(!known_unit(b))throw std::runtime_error("attempt to invert unknown coefficient factor");RatUnit c=a;if(!nonzero(a))return c;fmpq_div(c.q,a.q,b.q);for(size_t i=0;i<9;i++){if(b.e[i]==std::numeric_limits<int64_t>::min())throw std::runtime_error("unit exponent overflow");c.e[i]=checked_add_power(a.e[i],-b.e[i]);}return c;
}
inline Pol attach_nonnegative_powers(Pol p,const Powers&e){
 for(size_t i=0;i<9;i++){if(e[i]<0)throw std::runtime_error("negative cleared exponent");if(e[i])p=mul(p,sfpower(i,e[i]));}return p;
}
inline RatUnit add_or_subtract(const RatUnit&a,const RatUnit&b,bool subtract){
 if(!nonzero(b))return a;if(!nonzero(a))return subtract?negate(b):b;RatUnit c;Powers ea{},eb{};
 for(size_t i=0;i<9;i++){c.e[i]=std::min(a.e[i],b.e[i]);ea[i]=a.e[i]-c.e[i];eb[i]=b.e[i]-c.e[i];}
 Pol left=attach_nonnegative_powers(a.n,ea),right=attach_nonnegative_powers(b.n,eb);
 fmpz_t K,scale;fmpz_init(K);fmpz_init(scale);fmpz_lcm(K,fmpq_denref(a.q),fmpq_denref(b.q));
 fmpz_divexact(scale,K,fmpq_denref(a.q));fmpz_mul(scale,scale,fmpq_numref(a.q));fmpz_mpoly_scalar_mul_fmpz(left.p,left.p,scale,CTX);
 fmpz_divexact(scale,K,fmpq_denref(b.q));fmpz_mul(scale,scale,fmpq_numref(b.q));fmpz_mpoly_scalar_mul_fmpz(right.p,right.p,scale,CTX);
 if(subtract)fmpz_mpoly_sub(c.n.p,left.p,right.p,CTX);else fmpz_mpoly_add(c.n.p,left.p,right.p,CTX);
 fmpz_one(fmpq_numref(c.q));fmpz_set(fmpq_denref(c.q),K);fmpq_canonicalise(c.q);fmpz_clear(K);fmpz_clear(scale);normalize(c);return c;
}
inline bool same_canonical(const RatUnit&a,const RatUnit&b){
 if(!nonzero(a)||!nonzero(b))return !nonzero(a)&&!nonzero(b);return a.e==b.e&&fmpq_equal(a.q,b.q)&&fmpz_mpoly_equal(a.n.p,b.n.p,CTX);
}
struct ClearedPair{Pol numerator,denominator;};
inline ClearedPair independent_expansion(const RatUnit&a){
 ClearedPair p;p.numerator=a.n;fmpz_mpoly_one(p.denominator.p,CTX);
 for(size_t i=0;i<9;i++){if(a.e[i]>=0)p.numerator=mul(p.numerator,sfpower(i,a.e[i]));else p.denominator=mul(p.denominator,sfpower(i,-a.e[i]));}
 fmpz_mpoly_scalar_mul_fmpz(p.numerator.p,p.numerator.p,fmpq_numref(a.q),CTX);fmpz_mpoly_scalar_mul_fmpz(p.denominator.p,p.denominator.p,fmpq_denref(a.q),CTX);return p;
}
inline bool independent_cleared_identity(const RatUnit&a,const Pol&numerator,const Pol&denominator){
 auto p=independent_expansion(a);Pol left=mul(p.numerator,denominator),right=mul(numerator,p.denominator);return fmpz_mpoly_equal(left.p,right.p,CTX);
}
inline Pol parse_polynomial(const char*text){const char*names[3]={"k","tau","unused"};Pol p;if(fmpz_mpoly_set_str_pretty(p.p,text,names,CTX))throw std::runtime_error("polynomial parse");return p;}
