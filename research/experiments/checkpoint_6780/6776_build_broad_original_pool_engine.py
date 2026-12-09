from pathlib import Path
p=Path('work/6772_mass_ordered_automatic_completion_prefix.cpp').read_text()
p=p.replace('std::make_tuple(cm[j],nn,keys[j])>=std::make_tuple(cm[sourcepos.at(pool.back().key)],size_t(fmpz_mpoly_length(pool.back().value.n.p,CTX)),pool.back().key)','std::make_pair(nn,keys[j])>=std::make_pair(size_t(fmpz_mpoly_length(pool.back().value.n.p,CTX)),pool.back().key)',1)
p=p.replace('[&](const RowEntry&a,const RowEntry&b){return std::make_tuple(cm[sourcepos.at(a.key)],fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_tuple(cm[sourcepos.at(b.key)],fmpz_mpoly_length(b.value.n.p,CTX),b.key);}', '[](const RowEntry&a,const RowEntry&b){return std::make_pair(fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_pair(fmpz_mpoly_length(b.value.n.p,CTX),b.key);}',1)
p=p.replace('index<8','index<16',1)
p=p.replace('MASS_ORDERED_QQ_UNITIZER_CANDIDATES','BROAD_ORIGINAL_POOL_QQ_UNITIZER_CANDIDATES').replace('PASS_EXACT_MASS_ORDERED_AUTOMATIC_COMPLETION_PREFIX_ONLY_NOT_GLOBAL_NECESSITY','PASS_EXACT_BROAD_ORIGINAL_POOL_COMPLETION_PREFIX_ONLY_NOT_GLOBAL_NECESSITY')
Path('work/6776_broad_original_pool_completion_prefix.cpp').write_text(p)
