from pathlib import Path
p=Path('code/native_univariate_QQ_sparse.cpp').read_text().replace('// Exact elimination over QQ(q) only: every nonzero polynomial is inverted.','// Exact elimination over QQ[q,1/(q*(q^2-1)*(2*q-1))] only.')
p=p.replace('void primitive(Col&c)', '''static std::unique_ptr<Pol> allowed_D;
Pol badpart(const Pol&a){Pol h=a;while(fmpz_mpoly_total_degree_si(h.p,CTX)>0){Pol g=gcdp(h,*allowed_D);if(fmpz_mpoly_total_degree_si(g.p,CTX)==0)break;h=divexact(h,g);}if(fmpz_mpoly_total_degree_si(h.p,CTX)==0)fmpz_mpoly_one(h.p,CTX);return h;}
bool unit(const Pol&a){return one(badpart(a));}
void primitive(Col&c)''')
p=p.replace('if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);','Pol bad=badpart(h);Pol good=divexact(h,bad);if(!one(good))for(auto&[r,a]:c)a=divexact(a,good);')
p=p.replace('fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);','fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);allowed_D=std::make_unique<Pol>();const char* names[]={"q","x","y"};if(fmpz_mpoly_set_str_pretty(allowed_D->p,"q*(q^2-1)*(2*q-1)",names,CTX))throw std::runtime_error("D parse");')
p=p.replace('slong degree=fmpz_mpoly_total_degree_si(v.p,CTX),terms=', 'if(!unit(v))continue;slong degree=fmpz_mpoly_total_degree_si(v.p,CTX),terms=')
p=p.replace('Pol p=pivot.at(pr);auto affected=', 'Pol p=pivot.at(pr);if(!unit(p))throw std::runtime_error("nonunit pivot");auto affected=')
p=p.replace('EXACT_QQ_UNIVARIATE_GENERIC','EXACT_LOCALIZED_QQ_UNIVARIATE').replace('ALL_TARGETS_ZERO_EXACT_QQ_RATIONAL_FUNCTION_MEMBERSHIP','ALL_TARGETS_ZERO_EXACT_QQ_LOCALIZED_D_MEMBERSHIP')
Path('work/5262_localized_univariate.cpp').write_text(p)
