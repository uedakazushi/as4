from pathlib import Path
import json,hashlib
r=json.load(open('work/6986_actual_combined_row_projection_prefix_independent.json'));assert r['initial_row_projections']==2 and r['all_residual_columns_checked']==645
s=Path('work/6963_shared_kernel_module_method.tex').read_text();old='別途進めた二段の消去後の302行の保存行列へ、この関係を移して再検証する作業は残る。';assert old in s
s=s.replace(old,'二段消去後の302行でも、この十四行関係と別の二行関係を全646列の整数恒等式として再検証した。\n続いて両行を削除し、十列の合成と一段の消去を行った。642源・299行、三標的は合計316502項でなお非零である。\n実際の残余645列を別実装で有限体上の値として照合した。この照合を標数零の所属証明とはしない。')
s=s.replace('\\end{document}',r'''\paragraph{記録した演算の再構成検査.}
既存の七段の単元消去と三つの列置換を記録した順序で再実行し、
元の全保存値について、非圧縮データと圧縮データのバイトがともに完全一致することを確認した。
続く四行の削除と、未知因子 $2\kappa+1$ による一段の正確な商の消去でも、各段階の全バイトが一致した。
これにより、少数の検証済み入力と保存した演算から中間行列を正確に再構成できる。
未知因子が零になる閉係数へ使う結論は、引き戻した一様な所属等式に限る。
\end{document}''')
Path('work/6990_current_module_method.tex').write_text(s);Path('work/6990_previous_seven_viewed_image_sha.json').write_text(json.dumps({str(i):hashlib.sha256(Path(f'work/6963_view-{i}.jpg').read_bytes()).hexdigest()for i in range(1,8)},indent=2)+'\n')
