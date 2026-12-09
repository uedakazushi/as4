from pathlib import Path
import json,gzip
D=json.load(gzip.open('work/6856_k5_tau7_finite_row_candidates_finite_matrix.json.gz','rt'))
v=list(map(int,Path('work/6858_after_sparse_rows_unit_prefix_pivots.txt').read_text().split()));removed=set(v[3::2])|set(json.load(open('work/6886_latest_transported_row_reduction_report.json'))['removed_rows']);words=[w for w in D['word_rows']if w not in removed];assert len(words)==317
Path('work/6897_current317_word_manifest.txt').write_text(str(len(words))+'\n'+'\n'.join(map(str,words))+'\n')
s=Path('work/6854_finite_coefficient_point_rank_scan.cpp').read_text();a=s.index(' report<<"],\\\"seconds')
s=s[:a]+r'''
 Matrix stacked(points.size()*(ns+nt),nr);for(size_t h=0;h<points.size();h++)for(size_t j=0;j<ns+nt;j++)for(size_t r=0;r<nr;r++)nmod_mat_entry(stacked.m,h*(ns+nt)+j,r)=nmod_mat_entry(matrices[h]->m,r,j);
 Matrix null(nr,nr);slong dim=nmod_mat_nullspace(null.m,stacked.m);std::ofstream kernel(std::string(argv[3])+"_constant_kernel.txt");kernel<<nr<<" "<<dim<<"\n";for(slong j=0;j<dim;j++){for(size_t r=0;r<nr;r++)kernel<<(r?" ":"")<<nmod_mat_entry(null.m,r,j);kernel<<"\n";}std::cout<<"FINITE_MULTI_POINT_CONSTANT_COEFFICIENT_ROW_KERNEL_DIM "<<dim<<" seconds "<<elapsed()<<std::endl;
''' +s[a:]
s=s.replace(' report<<"],\\\"seconds\\\":"<<elapsed()', ' report<<"],\\\"finite_stacked_constant_row_kernel_dimension\\\":"<<dim<<",\\\"seconds\\\":"<<elapsed()')
Path('work/6897_multipoint_constant_row_kernel.cpp').write_text(s)
