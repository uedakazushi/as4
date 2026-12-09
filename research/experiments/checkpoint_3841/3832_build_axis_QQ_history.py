from pathlib import Path
s=Path('work/3540_exact_QQ_unit_pivot_prefix.cpp').read_text()
needle=' std::ifstream piv(argv[2]);';assert needle in s
setup=r'''
 std::vector<uint32_t> origkeys(ns+nt);for(auto &it:sourceids)origkeys[it.second]=it.first;
 std::ofstream history(std::string(argv[3])+".history",std::ios::binary);
 auto hw32=[&](uint32_t v){history.write((char*)&v,4);};
 auto hwstr=[&](const std::string&v){hw32(v.size());history.write(v.data(),v.size());};
 auto hwpoly=[&](const auto&poly){slong len=fmpq_mpoly_length(poly,CTX);hw32(len);for(slong k=0;k<len;k++){ulong ex[3];fmpq_mpoly_get_term_exp_ui(ex,poly,k,CTX);if(ex[1]||ex[2])throw std::runtime_error("axis history not univariate");hw32(ex[0]);fmpq_mpoly_get_term_coeff_fmpq(temp,poly,k,CTX);char*str=fmpq_get_str(nullptr,10,temp);hwstr(str);flint_free(str);}};
 hw32(0x41533448);hw32(std::stoul(argv[4]));
'''
s=s.replace(needle,setup+needle)
needle='  for(auto k:others){if(!cols[k])continue;auto&col=*cols[k];Poly factor(col.at(r));';assert needle in s
s=s.replace(needle,r'''  hw32(origkeys[j]);char*costr=fmpq_get_str(nullptr,10,co);hwstr(costr);flint_free(costr);hw32(others.size());
  for(auto k:others){if(!cols[k])throw std::runtime_error("history inactive other");auto&col=*cols[k];Poly factor(col.at(r));hw32(origkeys[k]);hwpoly(factor.a);''')
s=s.replace(' bool zero=true;', ' history.close();std::cout<<"QQ_PREFIX_HISTORY_EXPORTED "<<done<<" seconds "<<seconds()<<std::endl;\n bool zero=true;')
Path('work/3832_exact_axis_history.cpp').write_text(s)
