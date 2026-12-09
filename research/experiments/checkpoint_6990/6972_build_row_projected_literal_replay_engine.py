from pathlib import Path
s=Path('work/6951_export_resilient_known_factor_prefix.cpp').read_text();marker=' bool unitizer_pending=false;'
a=s.index(marker)
s=s[:a]+r'''
 // Optional exact augmented row projections, before any column operations.
 if(argc>8&&std::string(argv[8])!="-"){std::ifstream rp(argv[8]);size_t count;rp>>count;if(!rp)throw std::runtime_error("row projection header");std::set<uint32_t>projected;
  for(size_t id=0;id<count;id++){size_t support;uint64_t dropword;rp>>support>>dropword;if(!rp||support<2||!rowid.count(dropword))throw std::runtime_error("row projection support/drop");uint32_t dr=rowid.at(dropword);if(projected.count(dr))throw std::runtime_error("row already projected");std::vector<std::pair<uint32_t,RatUnit>>weights;std::set<uint32_t>distinct{dr};
   for(size_t h=1;h<support;h++){uint64_t word;std::string qq,num;rp>>word>>qq>>num;RatUnit rho;if(!rp||!rowid.count(word)||fmpq_set_str(rho.q,qq.c_str(),10))throw std::runtime_error("row projection keep/QQ");fmpq_canonicalise(rho.q);rho.n=parse_polynomial(num.c_str());for(auto&e:rho.e)rp>>e;normalize(rho);uint32_t rr=rowid.at(word);if(!rp||projected.count(rr)||!distinct.insert(rr).second)throw std::runtime_error("row reconstruction order or duplicate");weights.emplace_back(rr,std::move(rho));}
   bool negative=false,negative_nonzero=false;uint32_t negative_key=0;size_t checks=0;
   for(uint32_t j=0;j<cols.size();j++){const auto&c=*cols[j];RatUnit lhs;auto at=c.find(dr);if(at!=c.end())lhs=at->second;RatUnit rhs;std::vector<RatUnit>terms{lhs};for(auto&[rr,rho]:weights){auto v=c.find(rr);if(v==c.end())continue;RatUnit term=multiply(rho,v->second);rhs=add_or_subtract(rhs,term,false);terms.push_back(negate(term));}if(!same_canonical(lhs,rhs)||!independent_cleared_sum_is_zero(terms))throw std::runtime_error("actual augmented row reconstruction ZZ failed");checks++;if(j>=ns&&nonzero(lhs)&&!negative){terms.push_back(rational_constant("1"));if(independent_cleared_sum_is_zero(terms))throw std::runtime_error("actual target row plusone accepted");negative=true;negative_nonzero=true;negative_key=keys[j];}}
   if(!negative){if(!nt||independent_cleared_sum_is_zero({rational_constant("1")}))throw std::runtime_error("zero actual target coordinate plusone not rejected");negative=true;negative_key=keys[ns];}
   for(auto&c:cols)c->erase(dr);rows[dr].clear();projected.insert(dr);std::ofstream proof(std::string(argv[2])+"_row_projection_"+std::to_string(id)+"_applied.json");proof<<"{\"status\":\"PASS_INITIAL_LITERAL_AUGMENTED_ROW_PROJECTION_ALL_SOURCE_TARGET_ZZ_AND_NEGATIVE\",\"before_completed_pivots\":0,\"literal_file\":\""<<argv[8]<<"\",\"literal_relation_index\":"<<id<<",\"deleted_row\":"<<dropword<<",\"support\":"<<support<<",\"all_augmented_columns_independent_ZZ_checked\":"<<checks<<",\"actual_target_coordinate_plus_one_rejected\":true,\"changed_target_coordinate_was_nonzero\":"<<(negative_nonzero?"true":"false")<<",\"negative_target_key\":"<<negative_key<<",\"no_unknown_inverse\":true,\"seconds\":"<<elapsed()<<"}\n";
   std::cout<<"INITIAL_ROW_PROJECTION_ZZ_CERTIFIED drop "<<dropword<<" support "<<support<<" all_columns "<<checks<<" seconds "<<elapsed()<<std::endl;
  }std::string extra;if(rp>>extra)throw std::runtime_error("extra row projection input");
 }
''' +s[a:]
s=s.replace('if(prescribed)throw std::runtime_error("unitizer completion cannot combine with prescribed prefix");','',1)
s=s.replace('if(unitizer_pending){pc=unitizer_pc;pr=unitizer_pr;found=true;unitizer_pending=false;}else if(prescribed)', 'if(unitizer_pending&&!prescribed){pc=unitizer_pc;pr=unitizer_pr;found=true;unitizer_pending=false;}else if(prescribed)',1)
s=s.replace('pc=sourcepos.at(key);pr=rowid.at(word);found=true;}', 'pc=sourcepos.at(key);pr=rowid.at(word);found=true;if(unitizer_pending){if(pc!=unitizer_pc||pr!=unitizer_pr)throw std::runtime_error("literal completion/prescribed pivot mismatch");unitizer_pending=false;}}',1)
a=s.index(' while(elapsed()<budget){')
s=s[:a]+r'''
 std::map<size_t,std::vector<std::string>>literal_events;if(argc>9&&std::string(argv[9])!="-"){if(!prescribed)throw std::runtime_error("literal completion events require prescribed pivot file");std::ifstream ev(argv[9]);size_t n;ev>>n;if(!ev)throw std::runtime_error("event manifest header");for(size_t i=0;i<n;i++){size_t step;std::string path;ev>>step>>path;if(!ev||step>=expected)throw std::runtime_error("event manifest step");literal_events[step].push_back(path);}std::string extra;if(ev>>extra)throw std::runtime_error("extra event manifest");}
 size_t max_pivots=argc>10?std::stoull(argv[10]):std::numeric_limits<size_t>::max();
''' +s[a:]
s=s.replace('  current_pivot_count=pivots.size();size_t global_terms=0;','  current_pivot_count=pivots.size();if(pivots.size()>=max_pivots){stop="PIVOT_COUNT_LIMIT_PARTIAL_VALID_PREFIX";break;}auto event=literal_events.find(pivots.size());if(event!=literal_events.end()){for(auto&file:event->second)apply_unitizer_file(file);literal_events.erase(event);}size_t global_terms=0;',1)
Path('work/6972_row_projected_literal_completion_prefix.cpp').write_text(s)
