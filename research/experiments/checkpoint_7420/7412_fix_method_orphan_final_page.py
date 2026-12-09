from pathlib import Path
import shutil
p=Path('work/7406_verified270_and_cubic_search_methods.tex');s=p.read_text();shutil.copy2(p,'work/7412_first_fourteen_page_method.tex');shutil.copy2(p.with_suffix('.pdf'),'work/7412_first_fourteen_page_method.pdf')
a='さらに\\texttt{7397--7404}で$(19,29),(23,31)$を正確に評価し、十一anchorの全5940セルと出力RAWのSHA256を独立に確認した。十二点への制限で核次元は10となり、九列は有理数へ復元され、全十一anchorで整数恒等式を満たした。残る一列の復元は未了であり、復元九列も上の支持14行の一本以外は全実列の検証が未完である。これらを新しい全域恒等式として数えない。正式788と全分類未完の状態を維持して探索を続ける。'
b='さらに\\texttt{7397--7404}で$(19,29),(23,31)$を厳密に有理数評価し、十一anchorの全5940セルと出力RAWのSHA256を独立に照合した。十二点で核次元10、九列が有理数復元と全anchorの整数検査を通った。一列は未復元で、支持14行の一本以外は全実列未検証である。正式788と全分類未完を維持する。'
assert a in s;p.write_text(s.replace(a,b))
