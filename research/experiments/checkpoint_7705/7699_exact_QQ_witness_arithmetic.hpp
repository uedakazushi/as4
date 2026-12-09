#pragma once
#include "7191_fifteen_unit_stream_IO.hpp"
#define main old_fixed_GF_export_for_exact_QQ_not_called
#include "7663_export_fixed_kappa5_GF_univariate_matrix.cpp"
#undef main
#include <flint/fmpq_poly.h>
namespace ExactQQ {
struct Poly{fmpq_poly_t p;Poly(){fmpq_poly_init(p);}Poly(const Poly&a){fmpq_poly_init(p);fmpq_poly_set(p,a.p);}Poly(Poly&&a)noexcept{fmpq_poly_init(p);fmpq_poly_swap(p,a.p);}Poly&operator=(const Poly&a){if(this!=&a)fmpq_poly_set(p,a.p);return*this;}Poly&operator=(Poly&&a)noexcept{if(this!=&a)fmpq_poly_swap(p,a.p);return*this;}~Poly(){fmpq_poly_clear(p);}};
struct Z{fmpz_t z;Z(){fmpz_init(z);}~Z(){fmpz_clear(z);}};
struct Q{fmpq_t q;Q(){fmpq_init(q);}~Q(){fmpq_clear(q);}};
struct Value{Poly n;Exponents e{};};
std::vector<Poly>factors;std::map<std::pair<size_t,uint64_t>,Poly>power_cache;std::array<Z,256>kpower;std::array<int,15>varindex;
bool nz(const Poly&a){return !fmpq_poly_is_zero(a.p);}Poly mul(const Poly&a,const Poly&b){Poly c;fmpq_poly_mul(c.p,a.p,b.p);return c;}
const Poly&power(size_t i,uint64_t n){auto key=std::make_pair(i,n);auto it=power_cache.find(key);if(it!=power_cache.end())return it->second;Poly a;fmpq_poly_pow(a.p,factors.at(i).p,n);return power_cache.emplace(key,std::move(a)).first->second;}
Value read(std::istream&in){Value a;Q scale,c,pow;auto s=text32(in);if(fmpq_set_str(scale.q,s.c_str(),10))throw std::runtime_error("rational coefficient");fmpq_canonicalise(scale.q);std::array<int64_t,15>e;in.read((char*)e.data(),120);if(!in)throw std::runtime_error("powers");std::array<int64_t,15>constants{{5,0,0,0,0,4,6,0,0,3,9,-3,39,2,14}};
 for(size_t i=0;i<15;i++){if(e[i]<-1000000||e[i]>1000000)throw std::runtime_error("power bound");if(varindex[i]>=0)a.e[varindex[i]]=e[i];else{if(!constants[i])throw std::runtime_error("known factor zero");fmpq_set_si(c.q,constants[i],1);fmpq_pow_si(pow.q,c.q,e[i]);fmpq_mul(scale.q,scale.q,pow.q);}}
 auto n=r32(in);if(!n)throw std::runtime_error("zero input numerator");Z z;Q coef;for(size_t i=0;i<n;i++){auto ex=r32(in);if(ex>>16)throw std::runtime_error("exponent bound");auto x=ex&255,y=ex>>8;auto s=text32(in);if(fmpz_set_str(z.z,s.c_str(),10))throw std::runtime_error("numerator integer");fmpz_mul(z.z,z.z,kpower[x].z);fmpq_poly_get_coeff_fmpq(coef.q,a.n.p,y);fmpz_add(fmpq_numref(coef.q),fmpq_numref(coef.q),z.z);fmpq_poly_set_coeff_fmpq(a.n.p,y,coef.q);}fmpq_poly_scalar_mul_fmpq(a.n.p,a.n.p,scale.q);return a;
}
Value product(const Value&a,const Value&b){Value c;if(!nz(a.n)||!nz(b.n))return c;c.n=mul(a.n,b.n);for(size_t i=0;i<6;i++)c.e[i]=checked_add_power(a.e[i],b.e[i]);return c;}
Value difference(const Value&a,const Value&b,const Value&c){std::array<const Value*,3>t{{&a,&b,&c}};Value out;bool any=false;for(auto*v:t)if(nz(v->n)){if(!any){out.e=v->e;any=true;}else for(size_t f=0;f<6;f++)out.e[f]=std::min(out.e[f],v->e[f]);}if(!any)return out;for(size_t j=0;j<3;j++)if(nz(t[j]->n)){Poly p=t[j]->n;for(size_t f=0;f<6;f++){auto d=checked_add_power(t[j]->e[f],-out.e[f]);if(d<0||d>1000000)throw std::runtime_error("clearing bound");if(d)p=mul(p,power(f,d));}if(j)fmpq_poly_sub(out.n.p,out.n.p,p.p);else fmpq_poly_add(out.n.p,out.n.p,p.p);}return out;}
std::vector<Value>read_B(const char*file,const std::string&expected,const std::map<uint64_t,size_t>&index){As4StrictGzipInput gz(file);DigestInput in(gz);if(r32(in)!=0x41533456||r32(in)!=15||r32(in)!=1||r32(in)!=0||r32(in)!=4000000000u)throw std::runtime_error("virtual roles");auto n=r32(in);std::vector<Value>v(index.size());std::set<uint64_t>seen;for(size_t i=0;i<n;i++){auto w=r64(in);if(!seen.insert(w).second)throw std::runtime_error("duplicate word");auto it=index.find(w);if(it==index.end())skipvalue(in);else v[it->second]=read(in);}if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("virtual EOFCRC");if(in.finish()!=expected)throw std::runtime_error("VIRTUAL_RAW_SHA");return v;}
std::map<uint32_t,Value>read_L(const char*file,const std::string&expected,uint64_t row){As4StrictGzipInput gz(file);DigestInput in(gz);if(r32(in)!=0x41533456||r32(in)!=15||r32(in)!=0)throw std::runtime_error("operator roles");auto n=r32(in);std::map<uint32_t,Value>v;for(size_t j=0;j<n;j++){auto k=r32(in),n=r32(in);if(n>1||v.count(k))throw std::runtime_error("operator keys/count");Value a;if(n){if(r64(in)!=row)throw std::runtime_error("operator row");a=read(in);}v.emplace(k,std::move(a));}if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("operator EOFCRC");if(in.finish()!=expected)throw std::runtime_error("OPERATOR_RAW_SHA");return v;}
void integer(StreamWriter&out,const fmpz_t z){char*s=fmpz_get_str(nullptr,10,z);out.str(s);flint_free(s);}
}
