from pathlib import Path
s=Path('work/7368_multiple_exact_QQ_points.cpp').read_text().replace('if(argc!=4)return 2;','if(argc<6||(argc-4)%2)return 2;')
a=s.index('for(auto [K,T]:std::vector<');b=s.index('\nstd::set<uint64_t>words;',a)
s=s[:a]+'''std::set<std::pair<int64_t,int64_t>>seenpoints;
for(int ai=4;ai<argc;ai+=2){int64_t K=std::stoll(argv[ai]),T=std::stoll(argv[ai+1]);if(K<1||T<1||K>1000||T>1000||!seenpoints.emplace(K,T).second)throw std::runtime_error("invalidorduplicatepoint");points.push_back(std::make_unique<PointState>(K,T,prefix,ns,nt));}
'''+s[b:]
Path('work/7397_generic_exact_QQ_points.cpp').write_text(s)
s=Path('work/7369_multiple_exact_point_controls.py').read_text().replace('work/7368_multiple_exact_QQ_points','work/7397_generic_exact_QQ_points').replace('7369_','7397_').replace('FIVE','GENERIC')
s=s.replace("exe='work/7397_generic_exact_QQ_points';prefix=", "exe='work/7397_generic_exact_QQ_points';arguments=['19','29','23','31'];prefix=")
s=s.replace('[exe,str(inp),prefix,expected]','[exe,str(inp),prefix,expected,*arguments]').replace('[exe,path,pre,sha]','[exe,path,pre,sha,*arguments]')
Path('work/7397_generic_exact_point_controls.py').write_text(s)
