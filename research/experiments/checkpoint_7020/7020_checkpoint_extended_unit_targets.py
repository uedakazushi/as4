from pathlib import Path
from zoneinfo import ZoneInfo
import datetime,json,gzip,shutil
now=datetime.datetime.now(datetime.timezone.utc).astimezone(ZoneInfo('Asia/Tokyo')).isoformat();dest=Path('research/experiments/checkpoint_7020');dest.mkdir(exist_ok=True)
assert json.load(open('work/7004_current299_RREF_unit_products_summary.json'))['RREF_known_unit_product_candidates']==0
assert json.load(open('work/7009_shifted_known_unit_full_engine_controls.json'))['previous_method_still_nonzero']
summary='WIP788: 有理数行簡約の基底に現れる既知単元積を検出する列合成を実装し、前の有界探索が完了できない対照例で一段消去後の標的零と実標的改変時の非零を確認。実299行の273有界プールでは追加の基底単元積候補0。さらに単項式を掛けた既知因子の直接探索を実装し、直前の手法が完了できない別の対照例を解いた。有限体の偽の零は正確な有理数検査で拒否し、行簡約分母が素数で消える場合は除外検査を無効化して正しい所属を発見した。全旧対照例・実源列変換・改変負例・既知単元行列式を検証。実行列へのシフト探索と階数落ち点の一次ジェット診断は次の課題。主計算642源299行・三標的316502項は非零のまま。補助手法PDF十頁を構築・全頁表示確認。正式787・主三PDF51/1389/1386不変。全域必要性・全分類・監査・新規性は未完。'
next_action=Path('work/7020_next_action.txt').read_text();s=json.load(open('research/STATE.json'));s['updated_date']=now[:10]
s['migration_status'].update(remote_push='success_main_a8b7ed2dcf2768e98a44e7fbba1d7fac04cbf30d_verified_2026-11-05T20:06:30Z',local_repository='main787_plus_WIP788_unit_target_extensions_and_pending_jet_diagnostics',local_exact_verification=summary)
s['last_checkpoint'].update(kind='WIP788_RREF_unit_products_shifted_known_factor_targets_and_safe_QQ_filters',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,last_successful_push_utc='2026-11-05T20:06:30Z',last_successful_push_at_utc='2026-11-05T20:06:30Z',last_successful_push_commit='a8b7ed2dcf2768e98a44e7fbba1d7fac04cbf30d',last_verified_remote_sha='a8b7ed2dcf2768e98a44e7fbba1d7fac04cbf30d',last_verified_remote_at_utc='2026-11-05T20:06:30Z',active_verification='7001RREFbasisunitproductextension;7002QQZZ/realcoefficientnegative/legacyregressionsPASS;7005fullenginepositiveZERO/changedtargetNONZERO/oldmethodincompletePASS;7004REAL299bounded273pools0new4other;7006shiftedSFtargets+safeRREFmodfilter;7007falsemodzeroQQrejection/p-denominatorfallbackandallregressionsPASS;7009fullshiftedhcontrolZERO/changedtargetNONZERO/oldRREFmethodincompletePASS;7008actualscannerCOMPILEDnotrun;7010PDF10pages/allactuallyviewedQA7011;PRIMARY6985unchanged642src299rows3NONZERO316502terms;formal787unchanged',execution_status='active_research_WIP788_uniform_R13_lift_branch',runtime_status='working',save_status='local_checkpoint_ready_pending_push',standalone_WIP_method_PDF='work/7010_extended_known_unit_module_methods.pdf;10pages;allactuallyviewed;QA7011;noASclassificationclaim')
s['last_checkpoint']['verification'].append(summary)
for task in s['tasks']:
 if task['id']=='COVERAGE-001':
  task.setdefault('attempts',[]).append(dict(date=now[:10],outcome=summary))
  for name in ['7010_extended_known_unit_module_methods.tex','7010_extended_known_unit_module_methods.pdf','7009_shifted_known_unit_full_engine_controls.json','7004_current299_RREF_unit_products_summary.json']:
   task.setdefault('progress_artifacts',[]).append(str(dest/name))
Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/TASKS.md','research/HANDOFF.md']:
 p=Path(name);extra='\n\nNEXT\n'+next_action if name.endswith('HANDOFF.md')else'\n\n具体的手順は research/HANDOFF.md と research/STATE.json。';p.write_text(now+' — '+summary+extra+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\n\nNEXT\n'+next_action+'\n')
for number in range(7001,7021):
 for p in Path('work').glob(str(number)+'_*'):
  if not p.is_file()or p.name.endswith('.bin.gz')or p.suffix not in['.py','.cpp','.hpp','.json','.txt','.tex','.pdf','.gz']or p.stat().st_size>20000000:continue
  target=dest/p.name
  if p.stat().st_size>100000 and p.suffix not in['.gz','.pdf']:
   with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
  else:shutil.copy2(p,target)
print(summary,flush=True)
