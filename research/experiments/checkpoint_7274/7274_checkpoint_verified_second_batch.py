from pathlib import Path
import json,datetime,gzip,shutil
now=datetime.datetime.now(datetime.timezone.utc).isoformat(); dest=Path('research/experiments/checkpoint_7274');dest.mkdir(exist_ok=True)
r=json.load(open('work/7264_full_actual_second_batch_inverse_binding.json'))
assert r['sources']==636 and r['rows']==282 and r['status'].startswith('PASS')
summary='WIP789: 第二実batchは十二源組合せ・一PV、170932実係数整数恒等式・三実標的改変拒否をPASS。全親RAW/圧縮バイト逆SHAも約290秒PASS、新primary7262は636源282行gzip6・三標的非零。全逆検証後だけ旧7252cache解放。7270源項数サンプリング改良を実装し独立Sympy自動組合せ・全親RAW逆対照7271PASS、実データ適用は未実行。多項式源シフト補題と重み合算非単元反例7273PASS、探索実装は未完。主計画51頁と補助原稿7272七頁を二回構築、参照/欠字/overfull零、著者空欄。新頁の目視確認は次checkpointで実施（現時点未了）。正式788維持、完全分類・全域必要性・他Pzero・独立監査・新規性OPEN。'
next_action='まず7272補助原稿5/6/7頁と主計画50/51頁を表示確認してQA保存。次に7270_sampled_source_fill_R15_batch_prefixへ現primary7262をbudget240,maxPV2で適用。出力prefix7276、compact-only,-,auto,-,-,2。全実整数式・Cp/lambda/oldDest/alloriginalkeys保持。7250全親逆はparent7264のchildRAWを期待しgzip6で復元、親圧縮SHAも照合してから採用/旧cache解放。ディスク空き約978MB、親は全逆照合前に削除禁止。多項式シフト7273は補題のみ未実装、合算destination重みknownunit必須。全分類OPEN、約30分ごとmain通常push。'
s=json.load(open('research/STATE.json'));s['migration_status'].update(remote_push='success_main_444ab0e4e0772eb48ef6278b8142ac531d09bf2d_verified_2026-11-06T01:41:21Z',local_repository='main788_WIP789_verified_second_batch_primary636_282_gzip6',local_exact_verification=summary)
s['last_checkpoint'].update(kind='WIP789_verified_second_batch_source_fill_controls',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,last_successful_push_at_utc='2026-11-06T01:41:21Z',last_successful_push_utc='2026-11-06T01:41:21Z',last_successful_push_commit='444ab0e4e0772eb48ef6278b8142ac531d09bf2d',primary_module_path=r['child'],primary_module_raw_sha256=r['child_raw_sha256'],primary_module_compressed_sha256=r['child_compressed_sha256'],primary_gzip_level=6,primary_nonzero_sources=636,primary_stored_sources=636,primary_rows=282,candidate_full_parent_inverse_pending=False,save_status='verified_math_checkpoint_PDF_visual_pending',execution_status='active_research',formal_claim_count=788)
s['last_checkpoint']['verification'].append(summary)
Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/TASKS.md','research/HANDOFF.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\n'+next_action+'\n')
for n in range(7261,7275):
 for p in Path('work').glob(str(n)+'_*'):
  if not p.is_file() or p.stat().st_size>20000000:continue
  if p.name.endswith('.bin.gz'):
   if '_op_' not in p.name:continue
  elif p.suffix not in ['.py','.cpp','.hpp','.json','.txt','.gz','.tex','.pdf','.log']:continue
  t=dest/p.name
  if p.stat().st_size>100000 and p.suffix not in ['.gz','.pdf']:
   with gzip.GzipFile(str(t)+'.gz','wb',mtime=0) as f:f.write(p.read_bytes())
  else:shutil.copy2(p,t)
print(summary)
