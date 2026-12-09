from pathlib import Path
s=Path('work/4525_native_saved_pivots.cpp').read_text();anchor='using Col=std::unordered_map<uint32_t,Pol>;';extra=r'''
static std::ofstream BAD;static std::unordered_set<std::string> BADSEEN;
void record_bad(const Pol&a){
 if(fmpz_mpoly_total_degree_si(a.p,CTX)<=0)return;
 Pol h=a;fmpz_t g,c;fmpz_init(g);fmpz_init(c);
 for(slong k=0;k<fmpz_mpoly_length(h.p,CTX);k++){fmpz_mpoly_get_term_coeff_fmpz(c,h.p,k,CTX);fmpz_gcd(g,g,c);if(fmpz_is_one(g))break;}
 fmpz_mpoly_scalar_divexact_fmpz(h.p,h.p,g,CTX);fmpz_mpoly_get_term_coeff_fmpz(c,h.p,0,CTX);if(fmpz_sgn(c)<0)fmpz_mpoly_neg(h.p,h.p,CTX);
 const char*names[]={"qq","unused1","unused2"};char*cs=fmpz_mpoly_get_str_pretty(h.p,names,CTX);std::string value(cs);flint_free(cs);
 if(BADSEEN.insert(value).second)BAD<<value<<"\n";
 fmpz_clear(g);fmpz_clear(c);
}
''';s=s.replace(anchor,anchor+extra);s=s.replace('if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);','record_bad(h);if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);');s=s.replace(' for(auto&c:cols)primitive(*c);',' BAD.open(std::string(argv[2])+"_bad_polynomials.txt");for(auto&c:cols)primitive(*c);');s=s.replace('Pol p=pivot.at(pr);saved.push_back(pivot);','Pol p=pivot.at(pr);record_bad(p);saved.push_back(pivot);');s=s.replace('std::ofstream seq(', 'BAD.flush();std::ofstream seq(');Path('work/4540_native_localization_logger.cpp').write_text(s)
