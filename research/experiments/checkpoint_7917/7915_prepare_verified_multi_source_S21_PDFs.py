from pathlib import Path
import json
c=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert c['completed_unit_pivots_from_original_PL_root']==160 and c['source_AXPY_operations_completed']==3;R=json.load(open(c['active_prefix']+'_report.json'));V=json.load(open(c['active_literal_replay_certificate']));W=json.load(open('work/7800_S21_original_L_batch31_literal_restore.json'));assert V['status'].startswith('PASS_INDEPENDENT_LITERAL_S21_TRACE_MULTI_SOURCE_') and W['status'].startswith('PASS_') and R['output_raw_sha256']==V['output_raw_sha256']==W['output_raw_sha256'] and R['output_rows']==309 and not R['all_targets_zero'];assert V['actual_source_AXPY_integer_cell_identities']==296 and V['actual_Gaussian_changed_cell_ZZ_identities']==184704
prior=Path('work/7893_updated_S21_batch_progress_section.tex').read_text();s=prior.replace('通算159回','通算160回').replace('残余は689源、310語行','残余は688源、309語行').replace('25870957本','26055957本').replace('三標的の非零行数は310、310、310','三標的の非零行数は309、309、309');Path('work/7915_updated_S21_batch_progress_section.tex').write_text(s)
old=Path('work/7888_row_annihilator_transport_lemma.tex').read_text();up=old.replace('保存時点では十一組の厳密恒等式を得ており','通算159段の時点で十一組の厳密恒等式を得ており').replace('全十一組を別の有理数・整数多項式計算でも確認したが、\n列全体への適用と全出力の照合はまだ行っておらず、消去段数には加えない。','全十一組を別の有理数・整数多項式計算でも確認した。\nその後、一組の三源を全列へ適用し、全成分の照合と実復元まで完了した。次節に記す。');Path('work/7915_updated_row_transport_section.tex').write_text(up)
new=Path('work/7911_multi_source_preconditioner_proof_draft.tex').read_text()+r'''
実際の三源による構成列の全296成分と、実際の Gauss 操作で変える184704成分を
整数恒等式で照合し、全199149出力成分を照合した。
入力・演算記録・出力の全 RAW ハッシュと厳密な gzip 終端を検査し、検証済みの非活動の
候補出力だけを削除してから親と記録による全 RAW の実復元を行い、一致後に採用した。
二つの補助源に対する初等加算を二回、Gauss 操作を一回と数える。
従って通算160段、初等加算三回となり、残余は688源・309語行・三標的である。
三標的はいずれも309の非零成分を持ち、源所属は依然として未証明である。
出力分子は59272227項で、列単位の生成時の実測最大メモリは約36.1MiBであった。
保存済みの180秒・768MiB・空容量32MiBのガードを保ち、出力項数の有限上限を6000万項とした。
速度優位やアルゴリズムの停止性は主張しない。
'''+'\n'+Path('work/7904_derived_source_unit_projection_lemma.tex').read_text();Path('work/7915_verified_multi_source_and_derived_unit_section.tex').write_text(new)
a=Path('work/7893_original_S21_projected_and_multisource_methods.tex').read_text();assert prior in a and old in a;a=a.replace(prior,s).replace(old,up).replace('\\end{document}',new+'\n\\end{document}');Path('work/7915_original_S21_verified_multi_source_and_derived_methods.tex').write_text(a)
p=Path('as4_plan_ja_20261024_v1.tex');a=p.read_text();assert prior in a and old in a;a=a.replace(prior,s).replace(old,up).replace('\\end{document}',new+'\n\\end{document}');p.write_text(a)
snap=dict(completed_pivots_from_original_root=160,completed_source_AXPY_operations=3,row_projection_operations=2,rows_removed_by_projections=9,row_projection_exact_ZZ_identities=6237,output_sources=688,output_rows=309,target_rows=R['target_rows'],all_changed_cell_ZZ_identities_including_first_direct_pivot=26055957,all_targets_zero=False,active_prefix=c['active_prefix'],active_raw_sha256=R['output_raw_sha256'],active_literal_replay=c['active_literal_replay_certificate'],last_actual_literal_restore='work/7800_S21_original_L_batch31_literal_restore.json',total_unknown_numerator_terms=R['output_unknown_numerator_terms'],multi_source_preconditioner_applied=True,derived_source_batch_projection_implemented=False);Path('work/7915_S21_progress_PDF_snapshot.json').write_text(json.dumps(snap,indent=2)+'\n');print('VERIFIED_MULTI_SOURCE_PDFS_PREPARED')
