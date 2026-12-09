from pathlib import Path
from zoneinfo import ZoneInfo
import datetime,json,gzip,shutil
now=datetime.datetime.now(datetime.timezone.utc).astimezone(ZoneInfo('Asia/Tokyo')).isoformat();dest=Path('research/experiments/checkpoint_6850');dest.mkdir(exist_ok=True)
summary='WIP788: 再基底した三行関係でもう一行を削除し、さらに四行二件・六行三件の源のみの余因子関係を全679拡大列の独立整数恒等式と実標的改変負例で検証。全十八行の再構成式付きで348→330行へ削減。行列式計算は未知ピボットを含む正確なR商、独立120置換整数展開・行交換・既知単元分母・割れない商の拒否で検証した。共通因子零で階数が落ちる四行・六行対照もPASS。残す220705成分の全byte一致。三標的111264項・次数27/28/26は非零。一般化した方法の四頁PDFを再ビルド・全頁目視・QA。正式787・821pins・主三PDF51/1389/1386は不変。全域必要性・全分類・監査・新規性は未完。'
next_action=Path('work/6850_next_action.txt').read_text();s=json.load(open('research/STATE.json'));s['updated_date']=now[:10]
s['migration_status'].update(remote_push='success_main_1fe10f31047440f52c109636ca5a816053be73b6_verified_2026-11-05T17:36:31Z',local_repository='main787_plus_WIP788_exact_sparse_rows_through_support6',local_exact_verification=summary)
s['last_checkpoint'].update(kind='WIP788_exact_sparse_rows_through_support6_and_R_determinants',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,last_successful_push_utc='2026-11-05T17:36:31Z',last_successful_push_at_utc='2026-11-05T17:36:31Z',last_successful_push_commit='1fe10f31047440f52c109636ca5a816053be73b6',last_verified_remote_sha='1fe10f31047440f52c109636ca5a816053be73b6',last_verified_remote_at_utc='2026-11-05T17:36:31Z',active_verification='6832rebasedtriple/all679ZZ+negativePASS;6834all223970retainedbytesPASS.6838exactBareiss5x5/independent120permutationZZ/unknownquotientrejectionPASS;support4/6rankdrop/changedtargetcontrolsPASS.6840all5actualsupport4/6relations/all679ZZ+actualnegativePASS;6841all220705retainedrecordbytesPASS.6842fourpagegeneralmethodPDFbuilt/allpagesviewedQA.676src330rows3targets111264termsNONZERO. Formal787unchanged',execution_status='active_research_WIP788',runtime_status='working',save_status='local_checkpoint_ready_pending_push',standalone_WIP_method_PDF='work/6842_general_sparse_module_method.pdf;4pages;allpagesactuallyviewed;QA6842;notnewASclassificationclaim')
s['last_checkpoint']['verification'].append(summary);Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/TASKS.md','research/HANDOFF.md']:
 p=Path(name);extra='\n\nNEXT\n'+next_action if name.endswith('HANDOFF.md')else'\n\n具体的手順は research/HANDOFF.md と research/STATE.json。';p.write_text(now+' — '+summary+extra+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\n\nNEXT\n'+next_action+'\n')
for number in range(6831,6851):
 for p in Path('work').glob(str(number)+'_*'):
  if not p.is_file()or p.name.endswith('.bin.gz')or p.suffix not in['.py','.cpp','.hpp','.json','.txt','.tex','.pdf','.gz']or p.stat().st_size>20000000:continue
  target=dest/p.name
  if p.stat().st_size>100000 and p.suffix not in['.gz','.pdf']:
   with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
  else:shutil.copy2(p,target)
print(summary,flush=True)
