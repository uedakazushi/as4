from pathlib import Path
from zoneinfo import ZoneInfo
import datetime,json,gzip,shutil
now=datetime.datetime.now(datetime.timezone.utc).astimezone(ZoneInfo('Asia/Tokyo')).isoformat();dest=Path('research/experiments/checkpoint_6970');dest.mkdir(exist_ok=True)
assert json.load(open('work/6960_two_pivots_one_completion_independent.json'))['all_residual_columns_checked']==646
assert json.load(open('work/6959_actual_shared_kernel_support14_certificate_report.json'))['removed_rows']==[553713664]
summary='WIP788: 十四行の各余因子の重複計算を中止し、一つの長方形源行列のBareiss消去・正確な後退代入へ変更。行交換・既知単元分母を含む三例を独立な置換展開余因子で照合し、実行列の十四行関係を全648列の整数恒等式・実標的改変負例で約56秒で確認（証明書のみ、行は未削除）。別の二行関係も全648列で確認。圧縮6の実保存は時間切れ・不完全で失敗を記録し破損キャッシュを削除。圧縮1と保存前手順記録へ修正した再実行は完了し、二段消去・列合成一回で643源302行、三標的280817項・次数40/41/39は非零。全646残余列を独立有限体で照合PASS。未知因子を割った先祖のため一様R13所属証明の全閉係数への引戻しだけを使い、未知因子零点での所属の逆向きは主張しない。二つの行関係の最新302行への再照合・適用は未了。補助手法PDF八頁を構築・全頁表示確認。正式787・主三PDF51/1389/1386不変。全域必要性・全分類・監査・新規性は未完。'
next_action=Path('work/6970_next_action.txt').read_text();s=json.load(open('research/STATE.json'));s['updated_date']=now[:10]
s['migration_status'].update(remote_push='success_main_c7fa622184294eef8987bf2e72739a0f1c004983_verified_2026-11-05T19:13:30Z',local_repository='main787_plus_WIP788_shared_source_kernel_and_export_recovery',local_exact_verification=summary)
s['last_checkpoint'].update(kind='WIP788_shared_rectangular_kernel_all_source_target_certificate_and_recovered_export',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,last_successful_push_utc='2026-11-05T19:13:30Z',last_successful_push_at_utc='2026-11-05T19:13:30Z',last_successful_push_commit='c7fa622184294eef8987bf2e72739a0f1c004983',last_verified_remote_sha='c7fa622184294eef8987bf2e72739a0f1c004983',last_verified_remote_at_utc='2026-11-05T19:13:30Z',active_verification='6942endtoendknownfactorzero/changedtargetnonzero+codec6bytes/CRCcontrolsPASS;6943REALcomp6exportFAILEDtimeout124/unexpectedEOF,6953SHAlogcleanup;6951pre-exporttrace/tempfilenamefix,6952controlsPASS;6954REALretry2PVs1legacyunitizer643src302rowsNONZERO280817terms;6960ALL646independentfinite/event/PV/actualtargetnegativePASS;6945streamingpairall648ZZ+negativePASScertificateonly;6950separatecofactorsunfinishedstopped;6955/56sharedkernel,6957rankdropcontrols/6958independentpermutationoraclesPASS;6959actual14all648ZZ+negativePASS56s,certainlyNOTapplied;6962batchliteralreplayCOMPILED/pendingactual302recheck;6963methodPDF8pages/allviewedQA6964;formal787unchanged',execution_status='active_research_WIP788_uniform_R13_lift_branch',runtime_status='working',save_status='local_checkpoint_ready_pending_push',standalone_WIP_method_PDF='work/6963_shared_kernel_module_method.pdf;8pages;allactuallyviewed;QA6964;noASclassificationclaim')
s['last_checkpoint']['verification'].append(summary)
for task in s['tasks']:
 if task['id']=='COVERAGE-001':
  task.setdefault('attempts',[]).append(dict(date=now[:10],outcome=summary))
  for name in ['6963_shared_kernel_module_method.tex','6963_shared_kernel_module_method.pdf','6959_actual_shared_kernel_support14_certificate_report.json','6960_two_pivots_one_completion_independent.json']:
   task.setdefault('progress_artifacts',[]).append(str(dest/name))
Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/TASKS.md','research/HANDOFF.md']:
 p=Path(name);extra='\n\nNEXT\n'+next_action if name.endswith('HANDOFF.md')else'\n\n具体的手順は research/HANDOFF.md と research/STATE.json。';p.write_text(now+' — '+summary+extra+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\n\nNEXT\n'+next_action+'\n')
for number in range(6941,6971):
 for p in Path('work').glob(str(number)+'_*'):
  if not p.is_file()or p.name.endswith('.bin.gz')or p.suffix not in['.py','.cpp','.hpp','.json','.txt','.tex','.pdf','.gz']or p.stat().st_size>20000000:continue
  target=dest/p.name
  if p.stat().st_size>100000 and p.suffix not in['.gz','.pdf']:
   with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
  else:shutil.copy2(p,target)
print(summary,flush=True)
