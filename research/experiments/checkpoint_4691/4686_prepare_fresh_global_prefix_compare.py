from pathlib import Path
s=Path('work/4168_QQ_laurent_monomial_replay.cpp').read_text();cut=s.index(' std::ofstream seq(');s=s[:cut]+r'''
 if(argc<6)throw std::runtime_error("reference state argument required");
 if(pivots.size()!=totalsteps||totalsteps!=828)throw std::runtime_error("all828 pivots not replayed");
 std::unordered_map<uint32_t,uint32_t> positions;uint32_t active=0;
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){positions[keys[j]]=j;if(j<ns)active++;}
 std::ifstream ref(argv[5],std::ios::binary);if(!ref)throw std::runtime_error("missing reference");
 uint32_t rm=r32(ref),unused=r32(ref),rns=r32(ref),rnt=r32(ref);
 if(rm!=0x4153344B||unused||rns!=active||rnt!=nt||rns!=837||rnt!=2)throw std::runtime_error("reference header mismatch");
 std::unordered_set<uint32_t> seen;std::unordered_set<uint64_t> residualrows;
 for(uint32_t k=0;k<rns+rnt;k++){
  uint32_t key=r32(ref),count=r32(ref);if(!positions.count(key)||!seen.insert(key).second)throw std::runtime_error("reference source key mismatch");
  Col& actual=*cols[positions.at(key)];if(count!=actual.size())throw std::runtime_error("reference row count mismatch");std::unordered_set<uint64_t> seenrows;
  for(uint32_t j=0;j<count;j++){
   uint64_t rowkey=r64(ref);uint32_t nn=r32(ref);if(!ids.count(rowkey)||!seenrows.insert(rowkey).second)throw std::runtime_error("reference row key mismatch");
   uint32_t row=ids.at(rowkey);auto it=actual.find(row);if(it==actual.end())throw std::runtime_error("missing actual row");Pol expected;
   for(uint32_t a=0;a<nn;a++){
    uint32_t packed=r32(ref),len=r32(ref);if(packed>>24)throw std::runtime_error("reference exponent overflow");std::string coeff(len,0);ref.read(coeff.data(),len);if(!ref||fmpz_set_str(tmp,coeff.c_str(),10))throw std::runtime_error("reference coefficient invalid");ulong e[3]={packed&255,(packed>>8)&255,(packed>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(expected.p,tmp,e,CTX);
   }
   if((uint32_t)fmpz_mpoly_length(expected.p,CTX)!=nn||!fmpz_mpoly_equal(expected.p,it->second.p,CTX))throw std::runtime_error("fresh exact QQ residual coefficient mismatch");residualrows.insert(rowkey);
  }
  if(k%50==0)std::cout<<"FRESH_ALL828_QQ_EXACT_REFERENCE_COLUMN_PASS "<<k<<" "<<seconds()<<std::endl;
 }
 if(ref.peek()!=std::char_traits<char>::eof()||seen.size()!=positions.size()||residualrows.size()!=494)throw std::runtime_error("reference incomplete");
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"PASS_FRESH_ALL828_QQ_PREFIX_EQUALS_REFERENCE_ALL837_SOURCES_AND_TWO_TARGETS\",\"initial_sources\":"<<ns<<",\"exact_QQ_monomial_pivots\":"<<pivots.size()<<",\"residual_sources\":"<<active<<",\"targets\":"<<nt<<",\"residual_rows\":"<<residualrows.size()<<",\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"PASS_FRESH_ALL828_QQ_PREFIX_LITERAL_ALL_RESIDUAL_SOURCES_AND_TARGETS "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
''';Path('work/4686_fresh_all828_QQ_compare.cpp').write_text(s);print('Fresh all828 QQ prefix comparator prepared; no large new state output.')
