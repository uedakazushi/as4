from pathlib import Path
import shutil,json
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8119_before_main.pdf');shutil.copy2('work/8101_original_S21_verified_compressed_unit10_and_completion.pdf','work/8119_before_aux.pdf')
P=json.load(open('work/8113_discovery_unit11_compressed_producer_certificate.json'));V=json.load(open('work/8113_discovery_unit11_compressed_literal_compressed_replay.json'));assert V['status'].startswith('PASS_')
remark=r'''
\noindent\textbf{次の実計算。}
四源で作る次の単元の全源適用見積りは、55660892項、3570732102バイトであった。
この測定に基づいて展開後の上限を4\,GiBとし、圧縮後1.5\,GiB、分子項数6000万、
メモリと処理時間の別の制限を保持した。
実全出力は圧縮後1535152031バイトとなり、全成分と変更成分の整数恒等式の別検証に成功した。
実子を削除した後の全復元は実行中であり、この段は台帳の完了数にまだ加えていない。
'''
method=Path('work/8114_sparse_source_candidate_circuit_method.tex').read_text()
extra=r'''
\clearpage
\section{部分加群での候補探索と元の全座標での証明}
'''+method+r'''
小例では全四源・三座標から二源・二座標の作業加群を作り、
二段の単元消去を実全出力照合と削除後の復元で検証した。
遅延した源の更新を反映する回路を作り、独立記号計算と元の三座標での検証器の両方で、
三標的の全零を確認した。一方、省略した元の座標の標的だけを変えた例では、
同じ作業加群の計算が成功していても、元の全座標検証器は正しく拒否した。
標的を源のdonorにする記録と、作業加群に含まれない源を使う記録も拒否した。

源の選択では全親の入力と標準バイト数を照合し、二つの有限体での候補選択に用いる。
取り出した源と全標的の全座標は、実親と実出力で直接比較する。
これらの実装は小例の正負対照を通過したが、大きな探索加群への導入は準備段階である。
全源を含む検証済み親を、この作業用部分加群で置き換えたとは扱わない。
'''
for source,dest in [('work/8101_original_S21_verified_compressed_unit10_and_completion.tex','work/8119_original_S21_sparse_pool_positive_circuits.tex'),('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex')]:
 s=Path(source).read_text();assert '部分加群での候補探索と元の全座標での証明'not in s
 anchor='\\clearpage\n\\section{二つの零補助源を用いる可逆な二源の組替え}'
 assert anchor in s;s=s.replace(anchor,remark+'\n'+anchor).replace('\\end{document}',extra+'\n\\end{document}');Path(dest).write_text(s)
print('SPARSE_SOURCE_POOL_POSITIVE_CIRCUIT_NOTE_WRITTEN_G11_W_PENDING')
