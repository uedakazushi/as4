from pathlib import Path
p=Path('work/4177_exact_column_content.cpp').read_text();cut=p.index('std::ofstream contents');p=p[:cut]+r'''
 const char*names[3]={"s","q","u"};std::ofstream contents(std::string(argv[2])+"_contents.txt");size_t visited=0,nonconstant=0,nonmonomial=0,newpivots=0;
 for(size_t row=0;row<rows.size();row++){
  Pol h;bool first=true;
  std::vector<uint32_t>order;for(auto j:rows[row])if(j<ns)order.push_back(j);
  std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return fmpz_mpoly_length(cols[a]->at(row).p,CTX)<fmpz_mpoly_length(cols[b]->at(row).p,CTX);});
  for(auto j:order){if(first){h=cols[j]->at(row);first=false;}else h=gcdp(h,cols[j]->at(row));if(one(h))break;}
  if(!first&&fmpz_mpoly_total_degree_si(h.p,CTX)>0){nonconstant++;size_t len=fmpz_mpoly_length(h.p,CTX);if(len>1)nonmonomial++;char*ss=fmpz_mpoly_get_str_pretty(h.p,names,CTX);contents<<vkeys[row]<<"\t"<<ss;flint_free(ss);
   for(auto j:order){Pol q=divexact(cols[j]->at(row),h);if(fmpz_mpoly_length(q.p,CTX)==1){contents<<"\tpivot="<<keys[j];newpivots++;}}
   contents<<"\n";
  }
  visited++;if(visited%25==0)std::cout<<"SOURCE_ROW_CONTENT_PROGRESS "<<visited<<" nonconstant "<<nonconstant<<" nonmonomial "<<nonmonomial<<" monomial_quotients "<<newpivots<<" seconds "<<seconds()<<std::endl;
  if(seconds()>budget)throw std::runtime_error("row audit budget exhausted, no complete report");
 }
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"PASS_EXACT_SOURCE_ONLY_ALL_ROW_GCD_DIAGNOSTIC_NOT_RANK_OR_MEMBERSHIP_PROOF\",\"source_columns\":"<<ns<<",\"visited_rows\":"<<visited<<",\"nonconstant_row_gcd\":"<<nonconstant<<",\"nonmonomial_row_gcd\":"<<nonmonomial<<",\"monomial_quotient_candidates\":"<<newpivots<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_EXACT_ALL_SOURCE_ROW_GCD_DIAGNOSTIC "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
''';Path('work/4726_global_source_row_content.cpp').write_text(p)
