from pathlib import Path
import json,gzip,shutil,datetime,hashlib,subprocess
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
qa={'status':'PASS_FINAL_TWO_PASS_BUILD_ALL_EIGHT_CHANGED_PAGES_VISUALLY_INSPECTED','checked_at_utc':now,'changed_pages':{'main':[95,96,97,98],'aux':[76,77,78,79]},'pages':{'main':98,'aux':79},'author':'','files':{}}
for name in ['as4_plan_ja_20261024_v1.pdf','work/8281_original_S21_unit9_and_linear_row_kernel.pdf']:
 p=Path(name);qa['files'][name]=hashlib.sha256(p.read_bytes()).hexdigest()
for name in ['work/8281_main_build2.txt','work/8281_aux_build2.txt']:
 text=Path(name).read_text();assert not any(s in text for s in ['Overfull','Missing character:','There were undefined references','Rerun to get cross-references'])
Path('work/8281_PDF_QA.json').write_text(json.dumps(qa,indent=2)+'\n')
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert c['candidate_pool_completed_unit_pivots']==9 and c['candidate_pool_source_AXPY_operations']==167
assert c['active_raw_sha256']=='b8f9fc787af5e420903cfde9e5a2198302a3cc0033b57e22a928f29351c88ff6'
dest=Path('research/experiments/checkpoint_8282');dest.mkdir(exist_ok=True)
summary='WIP792/正式791/完全分類OPEN。checkpoint8271はmain6378b7d45a52ba8fca53e465a6df42fd6d79bb67へ2026-11-07T12:50:11Z保存。元full31 f396/globalGauss160と凍結677源a5ee/localGauss11+AXPY370を保持。cycle016の実圧縮G27による第9単元Gaussが完了。全18375成分、17820変更ZZ、別V、実子削除後freshW、全RAW/hash/EOF/kernel15seals、保持snapshotの物理hashと全RAW decodeを照合後のみpromote。現在155源131行、poolGauss9/AXPY167、NN26622993、RAW3097858897B/b8f9fc787af5e420903cfde9e5a2198302a3cc0033b57e22a928f29351c88ff6、圧縮1382574733B/74d4fab151c89dd1bec56bf342dbee0e49be523ca7f57a3722f7a4cc4143820f。三Tは全131行非零、NN[309479,322929,293625]、fresh knownunit0。実P274.096秒/V277.922秒/W402.726秒、RSS最大515.789MiB、総1032秒。開始時のworkspace reserve不足拒否は行列変更前で、既存Git blob cacheの全Git bytes照合回収とinactive6393全復元一致bytepack後に再実行した。旧cycle015物理guard失敗と区別する。全R候補105opsは元309三T0の証明ではない。旧39共通因子の再検査は現在全RAWを照合し非自明受理0、除去済み零行だけを因子消去成功と呼ばない。新8277はNc=A tau+BでuA+vB=既知unitのときH=(u-v tau)/GによりAの商上逆を明示し、A逆を全域で導入せず係数をRへ戻す。actual source178の二つのprimitive一次成分とm1/2/3を独立Sympyで照合、仮定なしの負例も確認。8278はUFDで互いに素な二生成元(a,b)の行idealに対しZj=Cj-alpha_j P-beta_j QとK=bP-aQが全rowkernelを生成することを証明、正例と共通因子があると失敗する負例を独立照合。8279はprimitive一次Ncを含む行idealが(Nc,g(k))へ還元される証明。いずれも古典代数の自足的補題で、新規性や大行列での実装完了を主張しない。main98/aux79、二回Lua最終警告確認と全変更8頁実view、著者空欄。元309全三T0、一般L/B必要性、全分類、独立監査、新規性はOPEN。'
next_action='保存成功を確認後、現在3.097GBのpool9からsource178のprimitive tau-linear成分を全inputSHA付き再bindし、商tau=-B/Aにおける一変数rowidealを計算する。A逆は商の上だけでHを用いてRへ戻し、未知除外を足さない。g0なら全源と三標的の厳密割算、g1なら明示unitcomb、gproperなら(Nc,g)と全source/targetの所属係数及びK=gP-NcQを独立検証してから新nonunit消去を実装する。実nonunit消去は未実装。代案はG27 muからQQ source divisionを選び8095で全NN/RAW比較、8254compressed E P/7978V/実子削除8111 E28 freshW/8249pool-onlysnapshotの新driverで低減する。plain8197/8133へ3GB入力を渡さない。8144 nested compressed loaderと8143 subset-aware compiler必須、凍結fullsourceは変更しない。最終7947で元full31全309三標的0と原資料/S21unitbindingを必ず検証する。旧因子39の同じ探索とsource単独unitimage探索を反復しない。20分から新long停止、25〜30分checkpoint、長いP/V/Wは保存直後に開始。認証設定変更不要、接続GitHub App exact-tree expected-head forcefalse FFと全元localbundleを保持。'
p=Path('research/STATE.json');s=json.load(open(p));s['last_checkpoint'].update(kind='WIP792_actual_pool_unit9_and_linear_row_kernel',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,save_status='checkpoint8282_App_FF_pending',execution_status='active_primitive_linear_row_ideal_next',current_PDF='main98_aux79_8281_verified',main_document_pages=98,standalone_WIP_method_PDF='work/8281_original_S21_unit9_and_linear_row_kernel.pdf',post_checkpoint_verified_progress=summary);s['migration_status']['local_exact_verification']=summary;s['migration_status']['local_repository']='main791_WIP792_fullsource11_candidatepool9_AXPY167';p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT\n'+next_action+'\n')
def cp(p):
 if not p.is_file() or p.stat().st_size>20_000_000 or p.suffix not in ['.py','.js','.cpp','.hpp','.json','.jsonl','.txt','.gz','.bin','.tex','.pdf']:return
 if '_matrix.' in p.name or '_before_' in p.name or '_page' in p.name or '_transfer_' in p.name:return
 t=dest/p.name
 if p.stat().st_size>100_000 and p.suffix not in ['.gz','.pdf']:
  with gzip.GzipFile(str(t)+'.gz','wb',mtime=0) as z:z.write(p.read_bytes())
 else:shutil.copy2(p,t)
for n in range(8274,8283):
 for p in Path('work').glob(str(n)+'_*'):cp(p)
for mask in ['8253_candidate_pool_cycle016*','8253_run_verified_pool_compound_compressed.py','8121_sparse_source_candidate_chain.json','8121_frozen_full_source_parent_ledger.json','7937_discovery_S21_branch_chain.json']:
 for p in Path('work').glob(mask):cp(p)
shutil.copy2('work/8270_transfer_remote_save_receipt.json',dest)
for p in Path('work/8121_candidate_source_pool_cache').glob('*'):cp(p)
print('CHECKPOINT8282_READY',len(list(dest.iterdir())))
