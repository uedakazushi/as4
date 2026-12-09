from pathlib import Path
header=r'''#pragma once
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
''';Path('work/7426_batched_exact_coefficient_domain_sum.hpp').write_text(header)
a='RatUnit sum;for(size_t i=0;i<r.words.size();i++)if(i!=r.drop&&c.count(r.words[i]))sum=add_or_subtract(sum,multiply(r.ell[i],c.at(r.words[i])),false);'
b='std::vector<RatUnit>terms;terms.reserve(r.words.size());for(size_t i=0;i<r.words.size();i++)if(i!=r.drop&&c.count(r.words[i]))terms.push_back(multiply(r.ell[i],c.at(r.words[i])));RatUnit sum=sum_coefficient_domain_terms_once(terms);'
for src,out in [('work/7382_strict_inverse_unit_row_projection.cpp','work/7426_batched_strict_unit_row_inverse.cpp'),('work/7421_strict_exact_domain_row_inverse.cpp','work/7426_batched_strict_domain_row_inverse.cpp')]:
 s=Path(src).read_text();assert a in s;s=s.replace(a,b);s='#include "7426_batched_exact_coefficient_domain_sum.hpp"\n'+s;Path(out).write_text(s)
s=Path('work/7422_exact_domain_row_codec_controls.py').read_text().replace('7422_','7428_').replace('work/7421_strict_exact_domain_row_inverse','work/7426_batched_strict_domain_row_inverse');Path('work/7428_batched_domain_codec_controls.py').write_text(s)
s=Path('work/7383_strict_projection_inverse_controls.py').read_text().replace('7383_','7428_unit_').replace('work/7382_strict_inverse_unit_row_projection','work/7426_batched_strict_unit_row_inverse');Path('work/7428_batched_unit_codec_controls.py').write_text(s)
