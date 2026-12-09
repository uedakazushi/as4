from pathlib import Path
import json,gzip,shutil,datetime,subprocess
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
dest=Path('research/experiments/checkpoint_7961');dest.mkdir(exist_ok=True)
full=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));local=json.load(open('work/7937_discovery_S21_branch_chain.json'))
assert full['completed_unit_pivots_from_original_PL_root']==160 and local['local_completed_unit_pivots']==2
assert json.load(open('work/7954_current_discovery_full_R_circuit_check.json'))['all_full_original_targets_zero'] is False
summary='WIP792/正式791/完全分類OPEN。全座標globalGauss160+sourceAXPY3/688源309行/RAWf396、探索localGauss2/686源149行/RAW376b不変。7946十源(source582+9donor)のactual候補は出力573735315B時点でfree32MiB guard失敗、完全出力もVも無く昇格せず、partialSHA/log/traceを7950保存して候補cacheだけ回収、親両方保持。7947は元の全実源と標的からR-linear source回路E/G/targetAXPYを全座標で検証するnative checker、源∈元M及び元T-currentT∈Mの帰納で最後全T零なら所属という十分補題7955を証明。逆元/射影同値/rank上界は不要、全係数はS21環限定。7951独立Sympy30式/正常3・拒否15（省略実源/Tだけ変更+freshSHA、target-source役割、µ/λ、context/EOFCRC）PASS。7953は実discovery trace21二段を後方依存trimして2源/7係数の回路へ、全traceRAW確認。7954は元全199149cell/全1867358101RAWbytes/EOFCRCを読んだ上でfull309行の先頭word34/T6000非零421項を検出、所属証明としてFAIL、37.74MiB/27.35秒。失敗は非所属証明でない。7956-58は永久共有headerを変えずzstd物理codecのみ追加、arith/tracebodyはheaderとmatrix拡張子を戻せば旧7908/7898と全文同じ。7959独立41式/既存13+zstd破損3拒否、1/2/3donor、actualtoy削除復元、zstd入出力PASS。7960旧版とtoy全matrix及びtraceRAW同一。実matrixのzstd置換/実次段はまだ未実行。64MiB診断7952: zstd9は23890549B/2.80秒、full性能未主張。PDFmain71/新aux52を二回ずつLua、変更main12/71とaux52実view、hbox/glyph/ref0/blankauthors。一般L/B必要性・全分類はOPEN。'
next_action='すぐ研究継続。fullparent31 RAWf396とdiscoveryparent7938 RAW376b保持。次はzstd codecで容量を確保：discoveryparent gzip全RAWをhashしながらzstd9/window27/checksumへ新tmp生成、別zstd-decode全RAW/hash/EOFを確認してから旧gzipを削除可能（親RAW不変/ledgerへphysical_pathを追加し全consumersを更新、数学trace変更なし）。tmp空579MiBなので親zstd推定300MiBは同時保持可。activeprefix_matrix.bin.zstは新7956reader/7958のみで読める、旧readerへ渡さない。先に7959全control・7960body/RAWcompatを確認し、7957producerでsource582/donorscalar7941case0/word4311744514を新7963等prefixに一段だけ実行。実出力NN60M/free32/RSS768/time180の既存guard維持、全output完了後に7958別V、初actualcodec出力は削除→parent+traceから7958restore全RAW一致してからlocalledgerへ昇格、global160には加算しない。親full31は最後の全target零回路の直接確認まで保持。7953compilerはtrace21actualだけ確認、24/27のparserはまだ独立適合試験が必要、最終native checkerは全actualinputと役割/係数/全T0だけを信頼する。現在2段回路は元word34で非零を検出、T∈Mでも非所属でも未証。以降の探索を進め三T全零後だけ7953+7947（必要ならcodec版）で元full309行全zero確認。代替history/source-preconditioningのNN低減案7944参照。大cache/work7862をGitへ入れず、root/physical261/B1/B2/L1/L2/oldlazy208/全trace保持。20min保存準備/25〜30min通常mainpush。'
state=Path('research/STATE.json');s=json.loads(state.read_text());z=s['last_checkpoint']
z.update(kind='WIP792_full_R_circuit_checker_tested_zstd_codec_tested_actual_next_step_pending',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,save_status='checkpoint7961_normal_main_push_pending',execution_status='active_next_lossless_zstd_parent_repacking_then_actual_ten_source',S21_full_coordinate_completion_implemented=True,S21_full_coordinate_completion_verified=False,current_PDF='main71_aux52_7955_verified',last_successful_push_at_utc='2026-11-06T21:50:48Z',remote_base=subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True,check=True).stdout.strip())
z['verification'].append(summary);s['migration_status']['local_exact_verification']=summary
state.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT\n'+next_action+'\n')
def cp(p):
 if not p.is_file()or p.stat().st_size>20000000 or p.suffix not in ['.py','.cpp','.hpp','.json','.txt','.gz','.bin','.tex','.pdf']:return
 t=dest/p.name
 if p.stat().st_size>100000 and p.suffix not in ['.gz','.pdf']:
  with gzip.GzipFile(str(t)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
 else:shutil.copy2(p,t)
for n in [7946,7947,7950,7951,7952,7953,7954,7955,7956,7957,7958,7959,7960,7961]:
 for p in Path('work').glob(str(n)+'_*'):cp(p)
cp(Path('/tmp/as4-research/7953_current_discovery_full_R_circuit.bin.gz'))
print('CHECKPOINT7961_SAVED')
