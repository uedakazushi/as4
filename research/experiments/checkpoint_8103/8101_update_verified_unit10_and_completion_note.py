from pathlib import Path
import shutil
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8101_before_main.pdf');shutil.copy2('work/8091_original_S21_compressed_complete_source_images.pdf','work/8101_before_aux.pdf')
old='圧縮した実全源像による次の一段は検証中である。\n元の全座標での160段、正式主張791、一般の必要性と完全分類の未解決状態は維持する。'
new=r'''圧縮した実全源像で第十段を完了した。
全79666成分と77131個の変更成分の整数恒等式が別検証で一致し、
実子を削除した後、別ファイルへ全2921423072バイトを復元して一致した。
圧縮後の実サイズは1248296333バイトで、二つの容量制限内であった。
源数678、行数141、全分子項数50488740となった。
三標的は各141座標で非零であり、その項数は120845、125809、111170である。
新しい既知単元成分は二個あった。
元の全座標での160段、正式主張791、一般の必要性と完全分類の未解決状態は維持する。

次の前処理候補は、実際の全成分で整数恒等式を照合し、項数と標準バイト数を比較した。
源1376では20852項が17213項へ減ったが、834852バイトが856525バイトへ増えた。
従って項数の減少だけでは保存容量の削減を保証しない。
両方が減る30変換を選ぶと、全体で64939項、2509111バイト減る見積りとなった。
165番の源は全成分で零になることも比較時に確認したが、これらはまだ候補であり、
実加群の更新には独立全出力検証と実削除後の復元を別途要求する。'''
lemma=Path('work/8099_two_source_completion_with_two_zero_auxiliaries.tex').read_text().split('係数行で')[0]
extra=r'''
\clearpage
\section{二つの零補助源を用いる可逆な二源の組替え}
'''+lemma+r'''
係数行で $b_j=(C_j)_w$ とし、$a_1b_1+a_2b_2=1$ ならば、
新しい源では $D_w=1$、$E_w=0$ となる。
既知単元 $U$ を合成した場合は、重みを $U$ で割ってこの形にする。
未知分子の逆数は使わない。
$E$ の式は $a_1,a_2$ を含まず、単元合成の大きな有理係数を避けて
残る生成元を選び直す方法となる。項数と実保存サイズは、実成分で別途評価する。

この補題は一般可換環上の恒等式であり、この六変換の実AS4加群への適用は未実装である。
独立の記号計算では、仮定を使わない四次行列の行列式1と逆変換、
仮定のイデアルによる全八係数の式、非単元の重みの例を確認した。
仮定の係数を変えた負例では、零になるという結論が実際に破れた。

探索の射影で零の補助源を用いる場合にも、元の省略座標での零を仮定しない。
六変換はその場合にも全ての元の源について可逆な初等変換として定義できる。
全源の添字を保持し、最後の元の全座標での標的の零を直接確認する。
'''
for source,dest in [('work/8091_original_S21_compressed_complete_source_images.tex','work/8101_original_S21_verified_compressed_unit10_and_completion.tex'),('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex')]:
 s=Path(source).read_text();assert old in s and '二つの零補助源を用いる可逆な二源の組替え'not in s;s=s.replace(old,new).replace('\\end{document}',extra+'\n\\end{document}');Path(dest).write_text(s)
print('VERIFIED_UNIT10_AND_GENERAL_COMPLETION_LEMMA_NOTE_WRITTEN')
