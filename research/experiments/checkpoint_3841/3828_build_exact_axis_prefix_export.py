from pathlib import Path
s=Path('work/3540_exact_QQ_unit_pivot_prefix.cpp').read_text();needle=' bool zero=true;';assert needle in s
export=r'''
 std::vector<uint32_t> allkeys(ns+nt);for(auto &it:sourceids)allkeys[it.second]=it.first;
 std::vector<uint64_t> allrows(rows.size());for(auto &it:rowids)allrows[it.second]=it.first;
 std::ofstream state(std::string(argv[3])+".state",std::ios::binary);auto w32=[&](uint32_t v){state.write((char*)&v,4);};auto w64=[&](uint64_t v){state.write((char*)&v,8);};
 uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;
 w32(0x41533453);w32(active);w32(nt);uint64_t exported=0;
 for(uint32_t j=0;j<ns+nt;j++)if(cols[j]){
  w32(allkeys[j]);w32(cols[j]->size());
  for(auto&entry:*cols[j]){
   w64(allrows[entry.first]);auto &poly=entry.second.a;slong len=fmpq_mpoly_length(poly,CTX);w32(len);
   for(slong k=0;k<len;k++){
    ulong ex[3];fmpq_mpoly_get_term_exp_ui(ex,poly,k,CTX);if(ex[1]||ex[2])throw std::runtime_error("not univariate axis state");w32(ex[0]);fmpq_mpoly_get_term_coeff_fmpq(temp,poly,k,CTX);
    char*str=fmpq_get_str(nullptr,10,temp);std::string co(str);flint_free(str);w32(co.size());state.write(co.data(),co.size());exported++;
   }
  }
 }
 state.close();std::cout<<"QQ_EXACT_RESIDUAL_EXPORTED "<<active<<" coefficients "<<exported<<" seconds "<<seconds()<<std::endl;
'''
s=s.replace(needle,export+needle);Path('work/3828_exact_axis_prefix_export.cpp').write_text(s)
