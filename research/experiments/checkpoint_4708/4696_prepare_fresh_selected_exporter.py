from pathlib import Path
import json
control=json.load(open('work/4696_global_exact_selected_columns_and_minor.json'))
Path('work/4696_global_selection.txt').write_text(' '.join(map(str,[control['n'],control['nt'],control['nrows']]+control['source_keys']+control['target_keys']+control['minor_row_keys']))+'\n')
p=Path('work/4686_fresh_all828_QQ_compare.cpp').read_text();cut=p.index(' if(argc<6)');p=p[:cut]+r'''
 if(argc<7)throw std::runtime_error("selection and output paths required");
 if(pivots.size()!=totalsteps||totalsteps!=828)throw std::runtime_error("all828 pivots not replayed");
 std::unordered_map<uint32_t,uint32_t> positions;uint32_t active=0;
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){positions[keys[j]]=j;if(j<ns)active++;}
 if(active!=837||nt!=2)throw std::runtime_error("fresh residual dimensions mismatch");
 std::ifstream selection(argv[5]);uint32_t sn,snt,snr;selection>>sn>>snt>>snr;
 if(sn!=304||snt!=2||snr!=494)throw std::runtime_error("selection header mismatch");
 std::vector<uint32_t> selected(sn+snt);std::unordered_set<uint32_t> unique;
 for(auto&key:selected){selection>>key;if(!selection||!positions.count(key)||!unique.insert(key).second)throw std::runtime_error("invalid selected key");}
 if(selected[sn]!=1666||selected[sn+1]!=1667)throw std::runtime_error("invalid selected targets");
 for(uint32_t j=0;j<sn;j++)if(positions.at(selected[j])>=ns)throw std::runtime_error("target used as source");
 std::vector<uint64_t> minor(sn);std::unordered_set<uint64_t> minorunique;
 for(auto&key:minor){selection>>key;if(!selection||!ids.count(key)||!minorunique.insert(key).second)throw std::runtime_error("invalid minor row");}
 std::string extra;if(selection>>extra)throw std::runtime_error("extra selection data");
 std::ofstream out(argv[6],std::ios::binary);if(!out)throw std::runtime_error("cannot write selected matrix");
 auto w32=[&](uint32_t v){out.write((char*)&v,4);};auto w64=[&](uint64_t v){out.write((char*)&v,8);};
 w32(0x41533447);w32(sn);w32(snr);w32(snt);for(auto key:selected)w32(key);for(auto key:minor)w64(key);
 std::unordered_set<uint64_t> residualrows;
 for(uint32_t key:selected){
  Col& col=*cols[positions.at(key)];std::vector<std::pair<uint64_t,uint32_t>> order;
  for(auto&[row,poly]:col)order.emplace_back(vkeys[row],row);
  std::sort(order.begin(),order.end());w32(order.size());
  for(auto [rowkey,row]:order){residualrows.insert(rowkey);Pol&poly=col.at(row);w64(rowkey);slong len=fmpz_mpoly_length(poly.p,CTX);w32(len);
   for(slong j=0;j<len;j++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,poly.p,j,CTX);if(ex[0]>255||ex[1]>255||ex[2]>255)throw std::runtime_error("output exponent overflow");uint32_t packed=ex[0]|(ex[1]<<8)|(ex[2]<<16);fmpz_mpoly_get_term_coeff_fmpz(tmp,poly.p,j,CTX);char*text=fmpz_get_str(nullptr,10,tmp);std::string coeff(text);flint_free(text);w32(packed);w32(coeff.size());out.write(coeff.data(),coeff.size());}
  }
 }
 if(residualrows.size()!=494)throw std::runtime_error("selected all-row union mismatch");
 for(auto key:minor)if(!residualrows.count(key))throw std::runtime_error("minor outside selected rows");
 out.close();if(!out)throw std::runtime_error("selected matrix output failed");
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"PASS_FRESH_ALL828_QQ_PREFIX_EXPORTED_SELECTED304_SOURCES_AND_TWO_TARGETS\",\"initial_sources\":"<<ns<<",\"exact_QQ_monomial_pivots\":"<<pivots.size()<<",\"residual_sources\":"<<active<<",\"selected_sources\":"<<sn<<",\"targets\":"<<snt<<",\"residual_rows\":"<<residualrows.size()<<",\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"PASS_FRESH_ALL828_QQ_PREFIX_EXPORTED_SELECTED304_SOURCES_AND_TWO_TARGETS "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
'''
Path('work/4696_fresh_global_prefix_selected.cpp').write_text(p)
