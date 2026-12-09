from pathlib import Path
import json
r=json.load(open('work/6959_actual_shared_kernel_support14_certificate_report.json'))['relations_in_deletion_order'][0];p=json.load(open('work/6945_current304_pair_certificate.json'));v=list(map(int,Path('work/6954_after_failed_export_retry_pivots.txt').read_text().split()));gone=set(v[3::2]);assert r['valid']and not(gone&set([r['deleted_row']]+r['retained_rows']))
relations=[dict(drop=r['deleted_row'],keep=r['retained_rows'],rho=r['rho']),dict(drop=p['proposed_deleted_row'],keep=[p['retained_row']],rho=[dict(QQscalar=p['rho_QQscalar'],unknown_numerator=p['rho_unknown_numerator'],known_factor_powers=p['rho_known_factor_powers'])])];assert relations[0]['drop']not in[relations[1]['drop'],*relations[1]['keep']]
lines=[str(len(relations))]
for q in relations:
 assert not gone&set([q['drop']]+q['keep']);lines +=[str(len(q['keep'])+1),str(q['drop'])]
 for row,a in zip(q['keep'],q['rho']):lines +=[str(row),a['QQscalar'],a['unknown_numerator'],' '.join(map(str,a['known_factor_powers']))]
Path('work/6962_current302_literal_row_relations.txt').write_text('\n'.join(lines)+'\n');Path('work/6962_current302_transported_relations_pending.json').write_text(json.dumps(dict(status='TWO_PROVED_OLD304_RELATIONS_TRANSPORTED_THROUGH_COLUMN_OPERATIONS_NOT_YET_RECHECKED_ON_CURRENT_SERIALIZED302',input='work/6954_after_failed_export_retry_factorized.bin.gz',literal_file='work/6962_current302_literal_row_relations.txt',relations=relations,removed_gaussian_rows=sorted(gone),no_relation_support_row_removed=True,proposed_rows_after_both=300,no_row_projection_actually_applied=True),indent=2)+'\n')
# Preserve old literal replay source; add certificate-only mode and support14.
s=Path('work/6885_exact_literal_row_relation_replay.cpp').read_text().replace('if(argc!=4)return 2;','if(argc!=4&&argc!=5)return 2;bool certificate_only=argc==5&&std::string(argv[4])=="--certificate-only";if(argc==5&&!certificate_only)throw std::runtime_error("unknown option");',1).replace('size>13','size>14')
a=s.index('As4GzipOutput output(prefix+');b=s.index('std::ofstream report(prefix+"_report.json")',a);old=s[a:b].replace('size_t removed_entries=0,removed_terms=0;','');s=s[:a]+'size_t removed_entries=0,removed_terms=0;if(!certificate_only){'+old+'}else{for(auto&c:cols)for(auto word:drops){auto it=c.find(word);if(it!=c.end()){removed_entries++;removed_terms+=fmpz_mpoly_length(it->second.n.p,CTX);}}}'+s[b:]
s=s.replace('report<<"{\\"status','report<<"{\\"certificate_only_no_matrix_exported\\":"<<(certificate_only?"true":"false")<<",\\"status',1).replace('\\"new_word_rows\\"','\\"proposed_new_word_rows_if_certificate_only\\"')
Path('work/6962_literal_row_replay_certificate.cpp').write_text(s)
