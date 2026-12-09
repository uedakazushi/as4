from pathlib import Path
s=Path('work/5855_double_surface_residual_profile.cpp').read_text();needle='std::cout<<"DOUBLE_RESIDUAL_PROFILE k "';assert needle in s
insert=r'''
if(kv==2&&tv==9){Mat rr(sn,rows.size()),cc(rows.size(),sn);nmod_mat_set(rr.a,sel.a);nmod_mat_transpose(cc.a,sel.a);auto r=nmod_mat_rref(rr.a),rc=nmod_mat_rref(cc.a);if(r!=300||rc!=300)throw std::runtime_error("basis rank");std::vector<U>rkeys(rows.size());for(auto&[key,pos]:rows)rkeys[pos]=key;std::vector<unsigned>pcols,prows;for(int i=0;i<300;i++){unsigned j=0;while(!nmod_mat_entry(cc.a,i,j))j++;pcols.push_back(selected[j]);j=0;while(!nmod_mat_entry(rr.a,i,j))j++;prows.push_back(j);}std::ofstream out("work/5856_double_surface_basis300.json");out<<"{\"proposal_only\":true,\"prime\":"<<P<<",\"k\":2,\"tau\":9,\"source_keys\":[";for(unsigned i=0;i<300;i++)out<<(i?",":"")<<keys[pcols[i]];out<<"],\"monomial_rows\":[";for(unsigned i=0;i<300;i++)out<<(i?",":"")<<rkeys[prows[i]];out<<"]}\n";}
'''
s=s.replace(needle,insert+needle);Path('work/5856_double_surface_select_basis.cpp').write_text(s)
