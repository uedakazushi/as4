#pragma once
#include "7191_fifteen_unit_stream_IO.hpp"
struct DomainRowRelation{std::vector<uint64_t> words;std::vector<RatUnit> ell;size_t drop=0;};
std::vector<DomainRowRelation> load_domain_relations(const char*path){std::ifstream f(path);size_t count;f>>count;if(!f||!count)throw std::runtime_error("row relations header");std::vector<DomainRowRelation>rs(count);std::set<uint64_t>drops;for(auto&r:rs){size_t n;uint64_t drop;f>>n>>drop;if(!f||n<2||!drops.insert(drop).second)throw std::runtime_error("row support/drop");r.words.resize(n);r.ell.resize(n);std::set<uint64_t>seen;bool found=false;for(size_t i=0;i<n;i++){std::string q,N;f>>r.words[i]>>q>>N;if(!seen.insert(r.words[i]).second)throw std::runtime_error("duplicate row inrelation");auto&a=r.ell[i];a.n=parse_polynomial(N.c_str());if(fmpq_set_str(a.q,q.c_str(),10))throw std::runtime_error("rowQQ");fmpq_canonicalise(a.q);for(auto&e:a.e)f>>e;normalize(a);if(r.words[i]==drop){r.drop=i;found=true;}}if(!f||!found||!nonzero(r.ell[r.drop]))throw std::runtime_error("coefficient-domain rowdrop coefficient mustbe nonzero");}for(auto&r:rs)for(size_t i=0;i<r.words.size();i++)if(i!=r.drop&&drops.count(r.words[i]))throw std::runtime_error("this batch musthave independent retained rows");std::string extra;if(f>>extra)throw std::runtime_error("extra rowrelationtext");return rs;}
using R15RowColumn=std::map<uint64_t,RatUnit>;
R15RowColumn read_row_column(std::istream&in,uint32_t&key,uint64_t&entries){key=r32(in);auto n=r32(in);R15RowColumn c;for(size_t i=0;i<n;i++){auto a=readitem(in);if(!c.emplace(a.word,std::move(a.value)).second)throw std::runtime_error("duplicate row");entries++;}return c;}
void write_row_column(StreamWriter&out,uint32_t key,const R15RowColumn&c){out.u32(key);out.u32(c.size());for(auto&[w,a]:c)out.item(w,a);}
void read_row_header(std::istream&in,uint32_t&ns,uint32_t&nt){if(r32(in)!=0x41533456||r32(in)!=15)throw std::runtime_error("AS4V15required");ns=r32(in);nt=r32(in);}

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
