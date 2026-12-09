from pathlib import Path
import json,gzip,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);V=decode('work/7524_six_lifted_physical261_covectors_lifted_covectors.bin.gz');B2=decode('work/7487_exact_second_virtual_source.bin.gz')[4000000000];M=json.load(open('work/7492_exact_lazy259_block_projection_manifest.json'));drops=set(M['projection']['delete_rows']);accepted=[]
for j,col in V.items():
 terms=[]
 for w,(q,e,F)in col.items():
  if w in B2:cq,ce,CF=B2[w];terms.append((q*cq,[a+b for a,b in zip(e,ce)],F*CF))
 assert terms and not zz(terms);weights=[dict(word=w,coefficient_q=str(q),coefficient_unknown_numerator=str(F).replace('^','**'),coefficient_known_factor_powers=list(e))for w,(q,e,F)in col.items()if w not in drops];accepted.append(dict(index=j,weights=weights))
Path('work/7526_restricted_quartic_input_relations.json').write_text(json.dumps(dict(status='EXACT_RESTRICTION_OF_LIFTED_QUARTIC_CANDIDATES_BOTH_VIRTUAL_SOURCE_PAIRINGS_ZERO_FULL_ACTUAL_PENDING',accepted=accepted,all_six_independent_B2_pairing_ZZ=True),indent=2)+'\n')
s=Path('work/7381_GJ_seven_reconstructed_unit_row_relations.py').read_text().replace('work/7379_independent_exact_anchor_check.json','work/7526_restricted_quartic_input_relations.json').replace('work/7380_actual_seven_degree2_relations_report.json','work/7525_six_quartic_all_actual_physical261_relations_report.json').replace('7381_','7526_')
s=s.replace('Adoption requires all original full source/target identities and full projected parent byte inverse.','Exact implicit row restriction requires all original full source/target identities. No new whole matrix RAW or byte inverse is claimed.')
Path('work/7526_GJ_six_restricted_quartic_relations.py').write_text(s)
