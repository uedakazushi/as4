from pathlib import Path
s=Path('work/5272_heap_localized_univariate.cpp').read_text()
a=s.index('void primitive(Col&c)');b=s.index('\n\nint main',a)
s=s[:a]+'''void primitive(Col&c){if(c.empty())return;
 fmpz_t content,tmp;fmpz_init(content);fmpz_init(tmp);fmpz_zero(content);
 for(auto&[r,a]:c){fmpz_poly_content(tmp,a.p);fmpz_gcd(content,content,tmp);if(fmpz_is_one(content))break;}
 if(!fmpz_is_one(content))for(auto&[r,a]:c)fmpz_poly_scalar_divexact_fmpz(a.p,a.p,content);
 fmpz_clear(content);fmpz_clear(tmp);
 for(int which=0;which<4;which++){Pol factor,quotient;fmpz_poly_set_coeff_si(factor.p,1,which==3?2:1);fmpz_poly_set_coeff_si(factor.p,0,which==0?0:which==2?1:-1);
 while(fmpz_poly_divides(quotient.p,c.begin()->second.p,factor.p)){
  bool all=true;for(auto&[r,a]:c)if(!fmpz_poly_divides(quotient.p,a.p,factor.p)){all=false;break;}if(!all)break;
  for(auto&[r,a]:c){if(!fmpz_poly_divides(quotient.p,a.p,factor.p))throw std::runtime_error("linear normalization nonexact");fmpz_poly_swap(a.p,quotient.p);}
 }
 }
}'''+s[b:]
s=s.replace('EXACT_LOCALIZED_QQ_HEAP_UNIVARIATE','EXACT_LOCALIZED_QQ_LINEAR_FACTOR_HEAP')
Path('work/5292_linear_factor_heap.cpp').write_text(s)
