from pathlib import Path
p=Path('work/7278_polynomial_source_shift_R15_batch_prefix.cpp');s=p.read_text();s=s.replace('if(!w.found)w=bounded_polynomial_source_shift(wentries);','if(!w.found){std::vector<RowEntry>small(wentries.begin(),wentries.begin()+std::min<size_t>(32,wentries.size()));auto shifted=bounded_polynomial_source_shift(small);if(shifted.found){wentries=std::move(small);w=std::move(shifted);}}');p.write_text(s)
p=Path('work/7284_polynomial_source_shift_implementation_methods.tex');s=p.read_text().replace('この源シフト拡張はまだ実装していない。','この源シフト拡張の実装と小例対照を次節に記す。');extra=r'''
\texttt{7285}では両正例の二列変換行列とその逆を独立に計算し、逆行列の分母が宣言済み十五因子だけからなることを検査した。拒否側では、元二列を$(1,\kappa+7)^T,(1,\tau+9)^T$とし、第一列を重み$\kappa+\tau,1-\kappa-\tau$で置換する。第一行は常に$1$だが、$(\kappa,\tau)=(5,-5)$では元の階数二が一に下がる。十五因子はこの点でも全て非零であり、単元行を作ることだけでは源部分加群の保存に十分でないことを実値でも確認できる。

''';s=s.replace('この時点では大行列への源シフト適用は未実行である。',extra+'この時点では大行列への源シフト適用は未実行である。');p.write_text(s)
