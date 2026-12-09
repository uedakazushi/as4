from pathlib import Path
s=Path('work/4733_source_rank_long_unit_engine.cpp').read_text();cut=s.index(' std::ofstream operations');s=s[:cut]+r'''
 if(nt)throw std::runtime_error("source-only diagnostic requires nt0");
 const ulong prime=1000000007;std::unordered_map<uint64_t,std::vector<uint32_t>>buckets;std::vector<int>signs(ns,1);std::vector<std::tuple<uint32_t,uint32_t,int>>duplicates;uint64_t totalterms=0,droppedterms=0;size_t distinct=0,zeros=0,rejections=0;
 auto mix=[](uint64_t&h,uint64_t a){h^=a;h*=1099511628211ULL;};
 for(uint32_t j=0;j<ns;j++){
  Col&c=*cols[j];if(c.empty()){zeros++;continue;}std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[r,a]:c)order.emplace_back(vkeys[r],r);std::sort(order.begin(),order.end());fmpz_mpoly_get_term_coeff_fmpz(tmp,c.at(order[0].second).p,0,CTX);int sign=fmpz_sgn(tmp)<0?-1:1;signs[j]=sign;uint64_t h=1469598103934665603ULL,terms=0;mix(h,order.size());
  for(auto [rk,r]:order){Pol&a=c.at(r);slong n=fmpz_mpoly_length(a.p,CTX);terms+=n;mix(h,rk);mix(h,n);
   for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);ulong coefficient=fmpz_fdiv_ui(tmp,prime);if(sign<0&&coefficient)coefficient=prime-coefficient;mix(h,e[0]);mix(h,e[1]);mix(h,e[2]);mix(h,coefficient);}
  }
  totalterms+=terms;bool found=false;
  for(auto rep:buckets[h]){Col&b=*cols[rep];bool equal=c.size()==b.size();Pol negative;
   if(equal)for(auto&[r,a]:c){auto it=b.find(r);if(it==b.end()){equal=false;break;}if(sign==signs[rep]){if(!fmpz_mpoly_equal(a.p,it->second.p,CTX)){equal=false;break;}}else{fmpz_mpoly_neg(negative.p,it->second.p,CTX);if(!fmpz_mpoly_equal(a.p,negative.p,CTX)){equal=false;break;}}}
   if(equal){duplicates.emplace_back(keys[j],keys[rep],sign*signs[rep]);droppedterms+=terms;found=true;break;}rejections++;
  }
  if(!found){buckets[h].push_back(j);distinct++;}
  if(j%50==0)std::cout<<"SIGNED_COLUMN_EXACT_DUPLICATE_PROGRESS "<<j<<" unique "<<distinct<<" duplicates "<<duplicates.size()<<" seconds "<<seconds()<<std::endl;
 }
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"PASS_EXACT_SIGNED_DUPLICATE_SOURCE_DIAGNOSTIC_NO_FULL_RANK_ASSERTION\",\"initial_source_columns\":"<<ns<<",\"zero_columns\":"<<zeros<<",\"distinct_columns\":"<<distinct<<",\"exact_signed_duplicate_columns\":"<<duplicates.size()<<",\"rejected_modular_hash_matches\":"<<rejections<<",\"initial_terms\":"<<totalterms<<",\"duplicate_terms\":"<<droppedterms<<",\"duplicates\":[";for(size_t i=0;i<duplicates.size();i++){auto [a,b,sg]=duplicates[i];report<<(i?",":"")<<"["<<a<<","<<b<<","<<sg<<"]";}report<<"],\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_EXACT_SIGNED_DUPLICATE_COLUMN_DIAGNOSTIC "<<distinct<<" "<<duplicates.size()<<" "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
''';Path('work/4736_signed_duplicate_column_diagnostic.cpp').write_text(s)
