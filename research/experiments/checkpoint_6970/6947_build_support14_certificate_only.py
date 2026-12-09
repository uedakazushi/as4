from pathlib import Path
s=Path('work/6852_exact_large_sparse_row_reduction.cpp').read_text().replace('if(argc!=4)return 2;','if(argc!=4&&argc!=5)return 2;bool certificate_only=argc==5&&std::string(argv[4])=="--certificate-only";if(argc==5&&!certificate_only)throw std::runtime_error("unknown option");',1).replace('size>13','size>14').replace('support2..13','support2..14')
a=s.index('As4GzipOutput output(prefix+');b=s.index('std::ofstream report(prefix+"_report.json")',a)
old=s[a:b];old=old.replace('size_t removed_entries=0,removed_terms=0;','')
s=s[:a]+'size_t removed_entries=0,removed_terms=0;if(!certificate_only){'+old+'}else{for(auto&c:cols)for(auto word:drops){auto it=c.find(word);if(it!=c.end()){removed_entries++;removed_terms+=fmpz_mpoly_length(it->second.n.p,CTX);}}}'+s[b:]
s=s.replace('PASS_EXACT_GCD_CANCELLED_SPARSE_ROW_REDUCTION_PARTIAL_NOT_GLOBAL_NECESSITY','PASS_EXACT_SUPPORT14_ROW_RELATIONS_CERTIFICATE_OR_PROJECTION_ONLY_NOT_GLOBAL_NECESSITY')
s=s.replace('<<",\\\"sources\\\":"<<ns','<<",\\\"certificate_only_no_matrix_exported\\\":"<<(certificate_only?"true":"false")<<",\\\"sources\\\":"<<ns',1)
s=s.replace('<<",\\\"new_word_rows\\\":"','<<",\\\"proposed_new_word_rows_if_certificate_only\\\":"',1)
s=s.replace('report<<"{\\"status','report<<"{\\"certificate_only_no_matrix_exported\\":"<<(certificate_only?"true":"false")<<",\\"status',1)
Path('work/6947_support14_exact_sparse_relation.cpp').write_text(s)
# Large-support controls in certificate-only mode.
s=Path('work/6852_large_sparse_row_controls.py').read_text().replace('for m in [12,13]:','for m in [14]:').replace('work/6852_exact_large_sparse_row_reduction','work/6947_support14_exact_sparse_relation').replace('6852_','6948_').replace('str(candidate),prefix]','str(candidate),prefix,\'--certificate-only\']').replace("report['new_word_rows']","report['proposed_new_word_rows_if_certificate_only']")
s=s.replace('SUPPORT_TWELVE_AND_THIRTEEN','SUPPORT_FOURTEEN_CERTIFICATE_ONLY').replace("records.append(dict(support=m", "assert report['certificate_only_no_matrix_exported']and not Path(prefix+'_factorized.bin.gz').exists()\n  records.append(dict(support=m")
Path('work/6948_support14_controls.py').write_text(s)
# Candidate discovery, not a proof.
s=Path('work/6946_current304_kernel_inventory.py').read_text().replace('if len(support)>13:','if len(support)>14:').replace('6946_current304_candidates','6949_current304_support14_candidates').replace('6946_current304_kernel_inventory','6949_current304_support14_inventory')
Path('work/6949_current304_support14_inventory.py').write_text(s)
