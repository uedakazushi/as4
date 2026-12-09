from pathlib import Path
import json,gzip,shutil,datetime,hashlib,importlib
now=datetime.datetime.now(datetime.timezone.utc).isoformat();dest=Path('research/experiments/checkpoint_8381');dest.mkdir(exist_ok=True)
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(10,501);x=c['cycles'][-1]
assert x['output_raw_sha256']=='2353080853cc6642859f802964698a5c23cc703160eabcbc033b7633d50554d3'
for f in ['work/8381_main_build1.txt','work/8381_main_build2.txt','work/8381_aux_build1.txt','work/8381_aux_build2.txt']:
 t=Path(f).read_text();assert 'Output written on'in t and not any(s in t for s in ['Overfull','Missing character:','There were undefined references','Rerun to get cross-references'])
Path('work/8381_PDF_QA.json').write_text(json.dumps(dict(status='PASS_TWO_FINAL_LUA_PASSES_BOTH_CHANGED_PAGES_ACTUALLY_VIEWED',main_pages=104,aux_pages=85,changed_main=[104],changed_aux=[85],author='',files={p:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in ['as4_plan_ja_20261024_v1.pdf','work/8361_original_S21_short_integer_quotient_units.pdf']}),indent=2)+'\n')
assert json.load(open('work/8377_unimodular_kernel_zero_certificate.json'))['status'].startswith('PASS_')
diagnostic=json.load(open('work/8375_G10_diagnostic_summary.json'));assert len(diagnostic['zero_sources'])==17
p=Path('work/8383_G10_triangular_preview_report.json')
if p.exists():
 v=json.load(open(p));assert v['status'].startswith('PASS_');preview=f"全8095費用preview完了、135候補中{v['accepted_sources']}源採用、NN{v['input_NN']}→{v['predicted_output_NN']}/RAW{v['input_RAW_bytes']}→{v['predicted_output_RAW_bytes']}B、全変更ZZ{v['all_changed_actual_source_ZZ']}、{v['seconds']}秒。実Eは未適用。";todo='freshsave直後 .venv/bin/python work/8380_run_verified_compressed_source_preconditioner.py work/8383_G10_triangular_preview work/8379_G10_triangular_independent_certificate.json を実行する。全P/V/actualchildclose freshW/fullhash/seal/snapshot/compiler後だけpromote。'
else:
 preview='全8095費用previewは未完、work/8383_triangular_cost_run.txt/partial scores参照、まだ成功扱いしない。';todo='実行中preview32875を確認。300秒native/330秒externalのguard失敗ならparent/ledger不変を記録し、同じ全135本を再実行せず、変更先非交差の小batchへ分けて各全inputSHA/canonical cost/ZZを確認する。成功なら8380actualEをfreshsave直後に行う。'
summary='WIP792/正式791/全分類OPEN。checkpoint8371はmain383963ed6074a0cd4ecfd66addfef723484dbf7b/2026-11-07T15:50:17Z保存。G10初回8372は実P前のdisk reserve不足約30MBで拒否、parent/ledger不変、保存済transfer全Gitbytes一致回収とinactive7470仮想点degree4JSON182MBのlosslessgzip/全byte一致/restoremanifest保持で158176572B確保後8374を実行。actualG10は691.647秒で全P227.125秒、sourceA210が作業全零、10AXPY、単元D35665項/127coords。全V17907ZZ/18156実cells→実圧縮childclose→freshW全同RAW/physicalhash/seal15→7988全fresh→8249snapshot→8143fullR candidate完了。pool10/AXPY501/154源130行/NN23166620/RAW3530182503B/SHA2353080853cc6642859f802964698a5c23cc703160eabcbc033b7633d50554d3、zstd1548989143B/SHA4f9063b4a7200acbab336529a162c0197cd0ccbecd78b0957009dd2109873152。countforecastと全RAW/NN/hash/trace一致、三T依然非零、freshknownunit0、元full31/global160と凍結677源/local11+370保持。8375全実入力hash付き128項/deg16extractで小分子112、4行、source1464が11/15項tau2/3の担体、全source_massでzero17本282/446/468/477/492/494/516/624/648/650/702/728/750/756/984/1127/1141。比例fingerprintは非零137群/新重複0、非所属主張無し。8377は関係UB*a*B+UC*b*C+rest=0とua+vb=1,u既知unitからCprime=C-(v/u)(UB/UC)B、Bprime=B+(u UC/UB)b Cprime+(u/UB)rest=0を証明。比例しないκ一次式二つならu,v非零QQ。小例で2E全P/V/実childclose freshWと別Sympy全source/target、負例3を確認。初回toy literal符号の誤りは独立assertで適用前拒否、修正後PASS、旧failurelog保持。実新行列には既に17zeroあるので新補題の大行列適用は不要でfallback。8379はlastG27全hash pinned fillcovectorからNc=k²+k+1/実N1419 cubic tauを使い、K商除算後QQκlinearへliftし残差Nc厳密割算で135源270AXPY候補を作成。未知Nc/F逆元をRに導入せず、全QQ恒等式/別Fraction convolution/literalR係数を確認。fillcovectorは現存実行列の一行ではない。'+preview+'main104/aux85へG10実結果と二段zero補題を追記、最終二Lua/変更二頁実view/overfull,glyph,ref,rerun0/著者空欄。一般L/B必要性、元full309三T0、全分類、独立監査/新規性OPEN。'
next_action=todo+'8380は8291の演算/検証/上限を維持しloaderのみ8334zero-awareへ置換、新G27 ancestorを復元可能。snapshotを終えるまで旧physicalを回収しない。前処理後は新全inputSHAでfresh Ns/source_massを再取得、zero282を次単元の補助源として保護する。四小row4144/4311744544と4296015904/68720525344のcarrier1464/他実Nsのknown-unitideal候補を、全QQ恒等式→別Integer/Sympy/actualscalarbind→fullsourcepreview→wholecanonicalcount→P/V/deleteWで進める。古いG10前小Nsやcovectorをactualrowと混同しない。新NN/RAW全減と4GiB/768MiB/60M/1536MiBphysical/time上限を保持。nextcycle/sourcecounterはactual完了時に更新、target三Tが作業0でも最終7947元full31全309座標/原資料S21bindingが必要。形式791、分類OPEN。成功save15分から準備/20分newlong停止/25–30分にAppsaveを含む。8370/8382helper max8MiB finaltree/expectedhead/forcefalse、元localcommitsbundle保持。節目で停止しない。'
s=json.load(open('research/STATE.json'));s['last_checkpoint'].update(kind='WIP792_actual_G10_verified_and_triangular_source_reduction',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,save_status='checkpoint8381_App_FF_pending',execution_status='active_triangular_E_cost_then_actual_after_save',current_PDF='main104_aux85_8381_verified',main_document_pages=104,standalone_WIP_method_PDF='work/8361_original_S21_short_integer_quotient_units.pdf',post_checkpoint_verified_progress=summary);s['migration_status']['local_exact_verification']=summary;Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT\n'+next_action+'\n')
def cp(p):
 if not p.is_file()or p.stat().st_size>20_000_000 or p.suffix not in ['.py','.js','.cpp','.hpp','.json','.jsonl','.txt','.gz','.bin','.tex','.pdf']:return
 if '_matrix.'in p.name or '_before_'in p.name or '_page'in p.name or '_transfer_'in p.name:return
 target=dest/p.name
 if p.stat().st_size>100_000 and p.suffix not in ['.gz','.pdf']:
  with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as z:z.write(p.read_bytes())
 else:shutil.copy2(p,target)
for p in Path('work').glob('8333_candidate_pool_cycle020*'):cp(p)
cp(Path('work/8333_run_verified_compressed_zero_aux_direct_G27.py'))
for n in list(range(8372,8378))+[8379,8380,8381,8382,8383]:
 for p in Path('work').glob(str(n)+'_*'):cp(p)
for p in ['work/8361_original_S21_short_integer_quotient_units.tex','work/8361_original_S21_short_integer_quotient_units.pdf','work/8121_sparse_source_candidate_chain.json']:cp(Path(p))
shutil.copy2('work/8370_transfer_remote_save_receipt.json',dest)
chunks=importlib.import_module('8366_chunk_large_exact_archive_artifacts').chunk_archive(dest);(dest/'exact_chunked_artifacts.json').write_text(json.dumps(chunks,indent=2)+'\n')
print('CHECKPOINT8381_READY',len(list(dest.iterdir())),len(chunks),preview)
