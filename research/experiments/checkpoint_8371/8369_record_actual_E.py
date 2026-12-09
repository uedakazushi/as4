from pathlib import Path
import json,hashlib,subprocess,datetime
folder=Path('work/8365_transfer_blobs');records=[]
assert json.load(open('work/8365_transfer_remote_save_receipt.json'))['status'].startswith('PASS_')
for p in folder.glob('*.bin'):
 b=p.read_bytes();sha=p.stem
 assert subprocess.check_output(['git','cat-file','blob',sha])==b
 records.append(dict(file=str(p),bytes=len(b),git_blob=sha,sha256=hashlib.sha256(b).hexdigest()));p.unlink()
Path('work/8369_exact_saved_transfer_cache_reclamation.json').write_text(json.dumps(dict(status='PASS_EXACT_GIT_OBJECT_BYTES_RETAINED_WITH_REMOTE_SAVE_AND_BUNDLE',receipt='work/8365_transfer_remote_save_receipt.json',records=records,total_reclaimed=sum(x['bytes']for x in records)),indent=2)+'\n')
section=r'''
\clearpage
\section*{保護した源変換と全体費用による実適用}
前節の10本の源から得た単元を固定し、その構成源と作業行列で零の源210を
保護した。残る131本について、担体 $\kappa^2+\kappa+1$ による分子の
多項式除算から源変換を作った。各係数は元の局所化環に属し、
変換は提供源を固定する可逆な列変換である。

変換前後の分子項数は17265728から17347949へ増えた一方、
標準保存量は1627072959から1623051667バイトへ減った。
同じ単元で続けて一行を消去する全体の厳密な数え上げでは、
項数は35010458から23166620、保存量は5428079700から3530182503バイトへ
減る。後者の数え上げは行列出力を保存せず、全成分の標準符号化と
全体ハッシュを計算したものであり、実消去の完了とは区別する。

131本の源変換自体は実適用した。全16769変更成分の整数係数恒等式と
全1570不変成分を別に照合し、三標的不変も確認した。
実出力を削除した後、親と変換記録のみから全出力を新たに再生成し、
全体のハッシュを照合した。さらに保護した10本の実成分と零の源210を
新出力から読み直し、次の単元恒等式の係数との結び付きを再確認した。

この段階の作業行列は155源131行であり、消去回数は9のままである。
元の完全な行列と別の凍結した全源の行列は保持する。
次の一行消去にも実出力の全成分照合と削除後の再生成が必要である。
元の全309座標における三標的の零と完全分類は未完である。
'''
for f in ['as4_plan_ja_20261024_v1.tex','work/8361_original_S21_short_integer_quotient_units.tex']:
 p=Path(f);s=p.read_text();assert '\\section*{保護した源変換と全体費用による実適用}'not in s
 p.write_text(s.replace('\\end{document}',section+'\n\\end{document}'))
for src,dst in [('work/8365_exact_Git_app_checkpoint.py','work/8370_exact_Git_app_checkpoint.py'),('work/8365_upload_exact_Git_app_checkpoint.js','work/8370_upload_exact_Git_app_checkpoint.js')]:
 Path(dst).write_text(Path(src).read_text().replace('8365','8370'))
Path('work/8370_transfer_uploaded_blobs.json').write_text('{}\n')
print('NOTE_ADDED_RECLAIMED',sum(x['bytes']for x in records))
