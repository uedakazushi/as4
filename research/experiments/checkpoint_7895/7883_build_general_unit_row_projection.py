from pathlib import Path
s=Path('work/7874_stream_S21_unit_row_projection.cpp').read_text().replace('struct RowRel{uint64_t a,d;RatUnit alpha,beta;};','struct RowRel{uint64_t d;Column coefficients;};').replace('argc!=8','argc!=6')
a=s.index(' std::ifstream pf(');b=s.index(' std::string prefix=',a)
s=s[:a]+''' std::ifstream pf(argv[2],std::ios::binary);DigestInput pi(pf);if(r32(pi)!=0x41533443||r32(pi)!=26)throw std::runtime_error("general row relation context");auto nr=r32(pi);if(!nr||nr>1000)throw std::runtime_error("bounded relation count");std::vector<RowRel>rr;std::set<uint64_t>drops;for(size_t i=0;i<nr;i++){RowRel r;r.d=r64(pi);uint32_t key;r.coefficients=literal_column(pi,key);if(key!=i||r.coefficients.size()<2||!r.coefficients.count(r.d)||!known_unit(r.coefficients.at(r.d))||!drops.insert(r.d).second)throw std::runtime_error("unit deleted row coefficient and distinct roles required");rr.push_back(std::move(r));}for(auto&r:rr)for(auto&[w,a]:r.coefficients)if(w!=r.d&&drops.count(w))throw std::runtime_error("all reconstruction anchors retained");if(pi.peek()!=std::char_traits<char>::eof()||pi.finish()!=argv[5])throw std::runtime_error("full relation input RAW SHA/EOF");
''' +s[b:]
s=s.replace('prefix=argv[4]','prefix=argv[3]').replace('argv[5]','argv[4]') # correct relation SHA again below
s=s.replace('pi.finish()!=argv[4]','pi.finish()!=argv[5]')
s=s.replace('tr.u32(25)','tr.u32(26)')
a=s.index('for(size_t i=0;i<nr;i++){auto&r=rr[i];tr.u64');b=s.index('out.u32(0x41533456)',a)
s=s[:a]+'''for(size_t i=0;i<nr;i++){auto&r=rr[i];tr.u64(r.d);writecol(tr,i,r.coefficients);}'''+s[b:]
a=s.index('for(auto&r:rr){std::vector<RatUnit>sum;');b=s.index('for(auto d:drops)',a)
s=s[:a]+'''for(auto&r:rr){std::vector<RatUnit>sum;for(auto&[w,a]:r.coefficients)if(c.count(w))sum.push_back(multiply(a,c.at(w)));if(!cleared_zero(sum))throw std::runtime_error("actual complete general row relation fails");checks++;}'''+s[b:]
Path('work/7883_stream_S21_general_unit_row_projection.cpp').write_text(s)
s=Path('work/7875_verify_restore_S21_unit_row_projection.cpp').read_text().replace('struct ExactRow{uint64_t retain,erase;RatUnit A,B;};','struct ExactRow{uint64_t erase;Column coefficients;};').replace('r32(t)!=25','r32(t)!=26').replace('trace25','trace26')
a=s.index(' for(size_t i=0;i<nr;i++){ExactRow');b=s.index('std::vector<uint32_t>keys;',a)
s=s[:a]+''' for(size_t i=0;i<nr;i++){ExactRow r;r.erase=r64(t);uint32_t key;r.coefficients=literal_column(t,key);if(key!=i||r.coefficients.size()<2||!r.coefficients.count(r.erase)||!known_unit(r.coefficients.at(r.erase))||!deleted.insert(r.erase).second)throw std::runtime_error("unit deleted coefficient and distinct roles required");relations.push_back(std::move(r));}for(auto&r:relations)for(auto&[w,a]:r.coefficients)if(w!=r.erase&&deleted.count(w))throw std::runtime_error("deleted anchor invalidates reconstruction");'''+s[b:]
a=s.index('for(auto&r:relations){std::vector<RatUnit>identity;');b=s.index('Column retained;',a)
s=s[:a]+'''for(auto&r:relations){std::vector<RatUnit>identity;for(auto&[w,a]:r.coefficients)if(c.count(w))identity.push_back(multiply(a,c.at(w)));if(!cleared_zero(identity))throw std::runtime_error("actual general source OR target row relation fails in ZZ");checks++;}'''+s[b:]
Path('work/7884_verify_restore_S21_general_unit_row_projection.cpp').write_text(s)
