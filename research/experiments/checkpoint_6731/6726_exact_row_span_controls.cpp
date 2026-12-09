#include "6725_exact_row_monomial_span.hpp"
int main(){try{
 initialize_known_unit_context();auto make=[](uint32_t key,const char*s){RowEntry e;e.key=key;e.value=from_polynomial(parse_polynomial(s));return e;};
 std::vector<RowEntry>positive{make(1,"17*tau+16"),make(2,"tau+16")};auto a=exact_row_monomial_span(positive);if(!a.found||a.nonzero_weights!=2)throw std::runtime_error("two-source comaximal control");
 std::vector<RowEntry>negative{make(3,"k+2"),make(4,"tau+1")};auto b=exact_row_monomial_span(negative);if(b.found)throw std::runtime_error("gcd one falsely implies QQ monomial span");
 std::vector<RowEntry>three{make(5,"k*tau+k+1"),make(6,"k*tau-k+2"),make(7,"k*tau+3*k+4")};auto c=exact_row_monomial_span(three);if(!c.found)throw std::runtime_error("three-source monomial control");
 std::vector<RowEntry>weighted=positive;weighted[0].value=multiply(weighted[0].value,divide_by_known_unit(from_polynomial(parse_polynomial("12*k^2*(tau-2)")),from_polynomial(parse_polynomial("(k+5)*tau-6*k+6"))));weighted[1].value=multiply(weighted[1].value,divide_by_known_unit(from_polynomial(parse_polynomial("-15*tau*(k+1)")),from_polynomial(parse_polynomial("(5*k+1)*tau+6*k-6"))));auto d=exact_row_monomial_span(weighted);if(!d.found)throw std::runtime_error("known-unit-weighted control");
 std::cout<<"PASS_EXACT_QQ_ROW_MONOMIAL_SPAN_WITH_PROVENANCE_ZZ_IDENTITIES_REAL_COEFFICIENT_NEGATIVES_AND_GCD_ONE_NONSPAN_CONTROL"<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
