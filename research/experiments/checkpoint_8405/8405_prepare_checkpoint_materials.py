from pathlib import Path
import json,hashlib,gzip,subprocess,shutil
records=[]
assert json.load(open('work/8392_transfer_remote_save_receipt.json'))['status'].startswith('PASS_')
for p in Path('work/8392_transfer_blobs').glob('*.bin'):
 b=p.read_bytes();assert subprocess.check_output(['git','cat-file','blob',p.stem])==b;records.append(dict(kind='exact_saved_git_blob',file=str(p),git_blob=p.stem,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()));p.unlink()
p=Path('work/7470_virtual_point_degree3_constraints.json');assert p.is_file()and not p.is_symlink() and not subprocess.check_output(['git','ls-files','--',str(p)]).strip();assert subprocess.run(['fuser','--',str(p)],capture_output=True).returncode==1
b=p.read_bytes();q=Path(str(p)+'.gz');assert not q.exists()
with gzip.GzipFile(str(q),'wb',mtime=0,compresslevel=3)as z:z.write(b)
assert gzip.decompress(q.read_bytes())==b
records.append(dict(kind='inactive_discovery_lossless_pack',file=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),backup=str(q),backup_bytes=q.stat().st_size,backup_sha256=hashlib.sha256(q.read_bytes()).hexdigest(),restore_python=f'import gzip,shutil; shutil.copyfileobj(gzip.open({str(q)!r},"rb"),open({str(p)!r},"wb"))'));p.unlink()
Path('work/8405_inactive_and_saved_cache_reclamation.json').write_text(json.dumps(dict(status='PASS_ALL_EXACT_BYTE_BACKUPS_AND_RESTORE_COMMANDS_BEFORE_RECLAMATION',records=records,net_reclaimed=sum(x['bytes']-x.get('backup_bytes',0)for x in records),workspace_free=shutil.disk_usage('.').free),indent=2)+'\n')
section=r'''
\clearpage
\section*{補助行を介した汎関数消去}
前節の $R$ 線形汎関数 $\varphi$ に対し、
\[
 \iota:R^n\longrightarrow R^{n+1},\qquad V\longmapsto(\varphi(V),V)
\]
とする。元の座標への射影は $\iota$ の左逆であるから、$\iota$ は単射であり、
源所属はその像で同値に保たれる。全源と全標的へ同じ写像を適用する必要がある。

$\varphi(D)=p$ が既知単元なら、補助行の $D$ 成分を使う通常の消去で、
任意の列 $C$ は
\[
 \iota(C)-p^{-1}\varphi(C)\iota(D)
       =(0,\ C-p^{-1}\varphi(C)D)
\]
になる。従って零の補助行を削除した全出力は、前節の $\Pi(C)$ と厳密に一致する。
既存の通常消去の全成分照合と、削除後の再生成をそのまま利用できる。
元の座標の行を削除したと解釈してはならない。

補助行の追加には、新しい実出力の検証を用意した。
全源・全標的の追加成分の整数係数恒等式、元の全成分の同一性、
全体の標準符号化とハッシュを別に確認する。
小例で実子を削除した後の再生成、改変した標的・元成分・汎関数などの十負例を確認した。
さらに補助行追加と既存消去を含む全記録からの入れ子状再生成、
元の座標を用いる変更していない証明回路検証も通した。
標的の追加成分を誤った場合は、元の座標での最終検証が拒否する例も確認した。

実源1464については前処理後も $\varphi(D)=\tau$ であり、源の再合成は不要である。
全体の出力見積りは153源130行、分子21640491項、3494322096バイトとなった。
入力より2340562項、499180523バイト増えるが、既存の実行上限4 GiB以内である。
この見積りは実行列を保存せず、全20280成分の整数係数恒等式と全体ハッシュを確認した。
実適用は、154源130行に補助行を加える段階と、その行を使う通常消去を区別して行う。

零の提供源を使う場合も、その作業投影での零を元の省略座標の零とみなさない。
完全な元の全309座標での三標的零と完全分類は、引き続き未完である。
'''
for f in ['as4_plan_ja_20261024_v1.tex','work/8361_original_S21_short_integer_quotient_units.tex']:
 p=Path(f);s=p.read_text();assert section not in s;p.write_text(s.replace('\\end{document}',section+'\n\\end{document}'))
for src,dst in [('work/8392_exact_Git_app_checkpoint.py','work/8406_exact_Git_app_checkpoint.py'),('work/8392_upload_exact_Git_app_checkpoint.js','work/8406_upload_exact_Git_app_checkpoint.js')]:Path(dst).write_text(Path(src).read_text().replace('8392','8406'))
Path('work/8406_transfer_uploaded_blobs.json').write_text('{}\n');print('EXACT_RESERVE_RECLAIM',sum(x['bytes']-x.get('backup_bytes',0)for x in records))
