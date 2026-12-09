from pathlib import Path
import json,gzip,shutil,datetime,subprocess
now=datetime.datetime.now(datetime.timezone.utc).isoformat();dest=Path('research/experiments/checkpoint_8033');dest.mkdir(exist_ok=True)
c=json.load(open('work/7937_discovery_S21_branch_chain.json'));g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'))
assert c['local_completed_unit_pivots']==7 and c['local_source_AXPY_operations']==248 and g['completed_unit_pivots_from_original_PL_root']==160
assert c['active_raw_sha256']=='b870d483367d490d780a52e9564f27ab23c28a0286445210604cf5939f9d651d'
V=json.load(open(c['cycles'][-1]['literal_replay_certificate']));W=json.load(open(c['cycles'][-1]['literal_restore_certificate']))
assert V['actual_output_cells_exactly_compared']==86324 and W['output_cells_restored_without_old_output']==86324
summary='WIP792/正式791/完全分類OPEN。元全座標globalGauss160/sourceAXPY3/688源309行/RAWf396は不変。8022の既存単元二段を実RAW出力で適用し、7986別Vが全86324出力成分/91190変更ZZ/1176倍率ZZ/全三RAWとEOFを照合、実RAW子を全closeした後freshFDへ7995で全1663702560Bを実復元・hash/sealしてPASS。localGauss7/sourceAXPY248/681源144行/NN42139270/RAWb870。三Tは各144非零、分子項数103018,107355,93881、全T0ではない。fresh全源knownunit0。zstd9物理snapshotはfree32MiB guardで680927232B途中停止、partial削除、complete source imageと全親/全literaltrace/全R,V,Wを保持して数学的成功とcache不可用を区別。8028は古い別検証fixtureのcanonical同一全SHA二コピーだけ、byte-exact gzip backup+別CRC/RAW確認+復元manifest後に除き11995294B回収、原本は不変。8029で更新後65座標の129既知単元多項式を厳密QQ探索し6源6候補と16源1候補。8030別Sympyが全7分子恒等式と45正規化donor係数を検証、全係数は既知S21unit、unknown因子逆なし。8032 workerは全源complete-image graphを全RAW再構成し、7候補を実fullsource preview、全T項数最小候補を選んで8005P/7958別V/実RAW子削除→8006literalRAWrestore/全sourcefresh走査を行う準備。現在は親の再構成中、次の単元消去は未検証・未promote。worker開始から1500秒guard、個別300秒、P前lastpushage<20min、snapshotのみ1650秒/free32 guard、圧縮zstd15でも全RAW/bytes/CRC同一を別decode後のみphysicalとする。全数学証明が通るまで台帳を進めない。日本語原稿を実二段/三T未零/7新候補/キャッシュ中断に更新、正式791維持、一般L/B必要性・全分類・独立監査・新規性は未完。'
next_action='8032実worker/session69750/log work/8032_actual_compound_unit8_run.txt を監視。currentはwork/8022_unit_batch_complete_source_image.json RAWb870d483367d490d780a52e9564f27ab23c28a0286445210604cf5939f9d651d、RAW1663702560B/681源144行/local7+AXPY248、物理cache無し。再構成graphは8022unit2→8018E52→8008multi4→7994unit1→7983E96→7968vinput→full31を全R再生、各全RAW/hash/sealを照合しallsourceを保持する。8030_unit7_candidate_scalars.jsonの7候補(fullcurrentSHA固定)を8004で全源実preview、最小全T項数を選び8005/7958/8006の全P/V/実削除W成功時だけlocal8/680源/AXPY248+donorsを追加、fresh7988全unit/smallN→8020solverへ。失敗や資源guardは保存してparent不変、未知因子を単元化しない。8032はphysicalparentを要求せずcompleteimageを保持、childsnapshot zstd15/window27/checksumを試しfullRAW独立decode後だけphysicalpromote、失敗でも全sourceimageを保持。新cycle完成後に次の実単元batch又はlastpivot protectedEでNNを減らす。sourceゼロ列を安易に削除しない（将来の多項式係数合成のauxslot）。最終T0でも探索projectionのみでは元の必要性証明にせず、7953 trace21/24/27/E28全系をfullRsource回路へコンパイル→7947で元full31の309全座標を実再計算し三T全零を確認する。global160をlocalへ合算しない。次pushは実成功時刻から約30分、20min以後新長計算禁止。'
p=Path('research/STATE.json');s=json.loads(p.read_text());z=s['last_checkpoint']
head=subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True,check=True).stdout.strip()
z.update(kind='WIP792_two_local_RAW_units_verified_fresh_seven_candidates',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,save_status='checkpoint8033_normal_main_push_pending',execution_status='active_8032_complete_source_reconstruction_then_compound_preview',S21_discovery_stage='seven_local_units_verified_three_targets_nonzero',S21_discovery_local_unit_pivots=7,S21_discovery_local_source_AXPY_operations=248,S21_discovery_active_prefix=c['active_prefix'],S21_discovery_active_raw_sha256=c['active_raw_sha256'],S21_discovery_active_matrix_file=c['active_matrix_file'],S21_discovery_all_targets_zero=False,remote_base=head,verified_remote_sha=head,last_successful_push_at_utc='2026-11-07T00:01:15Z')
z['verification'].append(summary);s['migration_status']['local_exact_verification']=summary;s['updated_date']=datetime.datetime.now(datetime.timezone.utc).date().isoformat();p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT\n'+next_action+'\n')
def cp(p):
 if not p.is_file()or p.stat().st_size>20000000 or p.suffix not in ['.py','.cpp','.hpp','.json','.jsonl','.txt','.gz','.bin','.vinput','.tex','.pdf']:return
 t=dest/p.name
 if p.stat().st_size>100000 and p.suffix not in ['.gz','.pdf']:
  with gzip.GzipFile(str(t)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
 else:shutil.copy2(p,t)
for n in [8022,8028,8029,8030,8031,8032,8033]:
 for p in Path('work').glob(str(n)+'_*'):cp(p)
for p in Path('/tmp/as4-research').glob('8022_*'):
 if p.suffix in ['.json','.gz']and '_matrix.'not in p.name:cp(p)
cp(Path('work/7937_discovery_S21_branch_chain.json'))
print('CHECKPOINT8033_SAVED')
