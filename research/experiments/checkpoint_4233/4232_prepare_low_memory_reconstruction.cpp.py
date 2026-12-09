from pathlib import Path
s=Path('work/4181_global_reconstruction_cached_monomials.cpp').read_text();s=s.replace('using namespace firefly;','using namespace firefly;\nstd::vector<unsigned> subset;')
s=s.replace('unsigned c=++*count;','if(!subset.empty()){std::vector<FFInt>selected;selected.reserve(subset.size());for(auto i:subset)selected.push_back(out.at(i));out=std::move(selected);}\nunsigned c=++*count;')
s=s.replace('std::vector<FFIntVec<N>>out(d->n*d->nt);','std::vector<FFIntVec<N>>out(subset.empty()?d->n*d->nt:subset.size());')
s=s.replace('auto d=load(argv[1]);','auto d=load(argv[1]);if(argc>4){std::ifstream sf(argv[4]);unsigned i;while(sf>>i){if(i>=d.n*d.nt)throw std::runtime_error("subset index out of range");subset.push_back(i);}if(subset.empty())throw std::runtime_error("empty subset file");}')
s=s.replace('if(baseline!=fast)throw std::runtime_error("optimized full output differs");','if(baseline!=fast)throw std::runtime_error("optimized full output differs");if(!subset.empty()){auto saved=subset;subset.clear();auto full=bb(v);subset=saved;if(fast.size()!=saved.size())throw std::runtime_error("subset size");for(unsigned k=0;k<saved.size();k++)if(fast[k]!=full[saved[k]])throw std::runtime_error("subset output differs from original index");}')
s=s.replace('r.set_tags(tags);','if(!subset.empty()){std::vector<std::string>chosen;for(auto i:subset)chosen.push_back(tags.at(i));tags=std::move(chosen);}r.set_tags(tags);')
Path('work/4232_low_memory_reconstruction.cpp').write_text(s)
Path('work/4232_subset_control_indices.txt').write_text('0\n302\n304\n607\n')
