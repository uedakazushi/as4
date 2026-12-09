# 現在の成果と一次文献の比較

資料確認日：Ingallsと関連する近年の文献は2026-12-09、既存の主要比較は2026-12-01〜03。研究第509版（分類本体477・モジュライ稿31）。一次資料の仮定・参照箇所と、現行原稿がそこから追加する内容を整理する。文献本文の確認、原稿内の証明、計算による確認、新規性の確認は別の状態であり、未確認の優先権を確定したとは扱わない。対象は標数零の代数閉体上の、連結局所有限・次数一生成・大域次元四・Hilbert 級数 $(1-t)^{-4}$ の AS 正則代数である。生成元数や Hilbert 級数の異なる四次元分類、指定された拡大構造の分類、可換点での変形分類とは範囲を区別する。

## MathSciNet・zbMATH Open と原典の照合（2026-12-09、文献比較第4版）

AMS の公開 [MR Lookup](https://mathscinet.ams.org/mrlookup) で著者・題名から書誌を検索し、[zbMATH Open API](https://api.zbmath.org/v1/) の著者・題名・arXiv 識別子の検索、収録文献の参照情報から関連論文を調べた。例えば [Nafari–Vancliff の AMS 照会](https://mathscinet.ams.org/mrlookup?au=Nafari&ti=graded+skew+Clifford+algebras+that+are+twists&format=bibtex&Search=Search)、[符号型に関する zbMATH 照会](https://api.zbmath.org/v1/document/_search?search_string=ti%3A%22Combinatorial+classification%22+%26+au%3AHigashitani&results_per_page=20)、[Ingalls の zbMATH 照会](https://api.zbmath.org/v1/document/_search?search_string=arxiv%3A2612.06596&results_per_page=3) を用いた。「four dimensional regular algebras」「quantum projective」「line scheme」「generalized Laurent polynomial rings」「double extension」と著者名も検索した。個別の MathSciNet review 本文の閲覧は認証画面までで、公開書誌・対応検索を利用した。zbMATH の API でも一部の書誌項目・引用情報には配信制限がある。定理番号と適用範囲は下記の原典で照合した。

| 原論文 | MathSciNet 書誌 | zbMATH Open | 比較箇所 |
|---|---|---|---|
| Vancliff, *Quadratic algebras associated with the union of a quadric and a line* (1994) | [MR1272579](https://mathscinet.ams.org/mathscinet-getitem?mr=1272579) | [Zbl 0837.16023](https://zbmath.org/589927) | [著者版](https://vancliff.utasites.cloud/R/QL.pdf) Example 1.5, Proposition 2.1, Corollary 3.4 |
| Vancliff–Van Rompay, *Four-dimensional regular algebras with point scheme, a nonsingular quadric* (2000) | [MR1757458](https://mathscinet.ams.org/mathscinet-getitem?mr=1757458) | [Zbl 0961.16019](https://zbmath.org/1488226) | [著者版](https://vancliff.utasites.cloud/R/k.pdf) Lemmas 1.1, 1.2(c) |
| Cassidy–Goetz–Shelton, *Generalized Laurent polynomial rings as quantum projective 3-spaces* (2006) | [MR2253666](https://mathscinet.ams.org/mathscinet-getitem?mr=2253666) | [Zbl 1104.16023](https://zbmath.org/5065130) | [著者版](https://web.archive.org/web/20140720130719id_/http://www.facstaff.bucknell.edu/tcassidy/GLPR.pdf) Theorems 1.1, 1.2, Proposition 4.4, Corollary 4.8 |
| Zhang–Zhang, *Double extension regular algebras of type (14641)* (2009) | [MR2529094](https://mathscinet.ams.org/mathscinet-getitem?mr=2529094) | [Zbl 1181.16026](https://zbmath.org/5610483) | 既出の Theorems 0.1–0.2；26族に課した拡大構造と bigrading |
| Cassidy–Vancliff, *Generalizations of graded Clifford algebras and of complete intersections* (2010) | [MR2580455](https://mathscinet.ams.org/mathscinet-getitem?mr=2580455) | [Zbl 1236.16026](https://zbmath.org/5665682) | [著者版](https://bpb-us-e1.wpmucdn.com/websites.uta.edu/dist/0/5123/files/2022/10/scliff.pdf) Proposition 4.5 |
| Cassidy–Vancliff, 同論文の訂正 (2014) | [MR3263968](https://mathscinet.ams.org/mathscinet-getitem?mr=3263968) | [Zbl 1303.16029](https://zbmath.org/6355588) | [訂正](https://doi.org/10.1112/jlms/jdu030)；base-point-free の意味 |
| Nafari–Vancliff, *Graded skew Clifford algebras that are twists of graded Clifford algebras* (2015) | [MR3274033](https://mathscinet.ams.org/mathscinet-getitem?mr=3274033) | [Zbl 1314.16015](https://zbmath.org/6422509) | [本文](https://arxiv.org/pdf/1204.0044) Lemma 2.2, Theorem 2.4 |
| Pym, *Quantum deformations of projective three-space* (2015) | [MR3366864](https://mathscinet.ams.org/mathscinet-getitem?mr=3366864) | [Zbl 1338.14007](https://zbmath.org/6458150) | [本文](https://arxiv.org/pdf/1403.6444) §3.2 (5) |
| Belmans–De Laet–Le Bruyn, *The point variety of quantum polynomial rings* (2016) | [MR3527537](https://mathscinet.ams.org/mathscinet-getitem?mr=3527537) | [Zbl 1378.16035](https://zbmath.org/6605730) | [本文](https://arxiv.org/pdf/1509.07312) Theorem 1 |
| Mori–Ueyama, *Noncommutative Knörrer’s periodicity theorem and noncommutative quadric hypersurfaces* (2022) | [MR4412580](https://mathscinet.ams.org/mathscinet-getitem?mr=4412580) | [Zbl 1528.16028](https://zbmath.org/7516276) | [本文](https://arxiv.org/pdf/1905.12266) Theorem 6.20, §6.4 |
| Higashitani–Ueyama, *Combinatorial classification of (±1)-skew projective spaces* (2023) | [MR4642244](https://mathscinet.ams.org/mathscinet-getitem?mr=4642244) | [Zbl 1537.14003](https://zbmath.org/7795672) | [本文](https://arxiv.org/pdf/2107.12927) Theorem 4.2, Examples 4.4, 5.5 |
| Hu–Mori, *Clifford quadratic complete intersections* (2024) | [MR4794245](https://mathscinet.ams.org/mathscinet-getitem?mr=4794245) | [Zbl 1577.16015](https://zbmath.org/7922693) | [本文](https://arxiv.org/pdf/2302.04446) Theorem 3.21；通常 Clifford 同型類と可換な二次完全交差 |

今回の2つの出発点である [Ingalls, arXiv:2612.06596](https://zbmath.org/903283191) と [Smith, arXiv:2610.25541](https://zbmath.org/903218088) は zbMATH の arXiv レコードに表題・著者・識別子がある。照会時に両稿に一致する MR 番号は得られなかった。Nafari の[幾何計算](https://zbmath.org/900570736)も arXiv レコードであり、[v2 の §3.1](https://arxiv.org/pdf/2209.02818)を確認した。MathSciNet の照会で Davies の掲載情報（[MR3490085](https://mathscinet.ams.org/mathscinet-getitem?mr=3490085), J. Algebra 457 (2016), 323–360）を補い、Mori–Smith の原著 [MR3421098](https://mathscinet.ams.org/mathscinet-getitem?mr=3421098) と訂正 [MR3715223](https://mathscinet.ams.org/mathscinet-getitem?mr=3715223) の対応も確認した。後者について今回増えた確認は書誌上の対応であり、訂正全文の確認状況は下記のとおりである。

**原稿への帰結。** Higashitani–Ueyama の3つの非可換射影スキームの同型類に属する、4変数符号型の通常の代数同型類は、三角積が負となる個数 $0,2,4$ の順に $3,5,3$ 個である。楕円族で現れた2つの異なる代数はその最初の類に入る。整二次曲面商の命題5.1は「全三角積が $+1$」という既存の多項式 twist 判定と、固定した $Q,\sigma$ への全射条件を結び付ける。Vancliff–Van Rompay の $R_\lambda$ と対角多項式 twist は同じ $(Q,\sigma)$ の商を持つが、第1射影の滑らかな二次曲面成分が $R_\lambda$ を量子多項式族の通常 twist の像から区別する。この議論は像閉包全体からの排除を与えない。Clifford twist の命題11.4では、Cassidy–Vancliff の一般定理の逆方向が**ある補助環を選べる**という主張であることを明記した。

**Pym と Cassidy–Goetz–Shelton。** Pym §3.2 は (5) の後で CGS の定理1.1を参照する。両著者版の表示を比較すると、$p_0,p_1\ne1$ かつ $p_1/p_0\notin\{1,-1\}$ では次数付き同型にならない。関係空間 $R$ の交わり $R\cap\bigwedge^2 V$ が決める平面を零にした商において、1本の二次関係が対称かどうかが異なる。比較相手は CGS の著者版定理1.1に明示された6関係であり、全ての generalized Laurent polynomial rings を対象とする主張ではない。Pym の (5) 自体には反復 Ore 表示があり、任意の $F$ でその軌道閉包内の量子多項式環を明示できる。CGS の別族 $C(r,\alpha)$ については §4 の仮定と、点スキーム上の自己同型の位数・中心上有限性を分けて記載した。

**周辺の検索結果。** Lu–Palmieri–Wu–Zhang（[Zbl 1193.16014](https://zbmath.org/5154884)）の二生成元の分類と Rogalski–Zhang（[Zbl 1254.16020](https://zbmath.org/6052240)）の三生成元の分類では、次数1の生成空間が本稿の4次元の場合と異なる。一般化 Laurent 多項式環に対する [Goetz の fat point の論文](https://zbmath.org/5166803)、具体例の直線スキームに関する [Chandler–Vancliff](https://zbmath.org/6470614) と [Tomlin–Vancliff](https://zbmath.org/6851789)、[Bhatoy の arXiv レコード](https://zbmath.org/903238650)も確認した。個別の幾何計算や索引の候補件数から as4 の277成分との全対応を推定しない。

## 楕円族、Clifford 型、中心拡大と二次曲面商（2026-12-09、文献比較第3版）

| 一次資料と位置 | 原典の対象と本稿で得る比較 |
|---|---|
| S. P. Smith, *The four-dimensional Sklyanin algebras revisited*, Theorems 3.6, 3.23, Corollary 3.9, Remark 3.26。[固定版](https://arxiv.org/pdf/2610.25541v1) ／ Chirvasitu–Kanda–Smith, *Feigin and Odesskii's elliptic algebras*, Proposition 3.4, Corollaries 3.20, 5.2–5.3, Theorem 4.3, Propositions 5.1, 5.5。[原論文](https://arxiv.org/pdf/1812.09550) | 複素数上。幾何表示と $Q_{4,1}(E,s)$ のパラメータは $t=-2s$。$E[4]$ のうち4点は可換環、位数4の12点は2組内が可換・組間が反可換な同一の通常同型類。これらの関係表示は Smith に既出。一定の関係階数6と $E\setminus E[8]$ での通常開部への所属から、その2軌道の $Z_{\rm Sk}\cap Z_{\rm q}$ への包含が従う。交わり全体は決定していない。$Q_{4,3}$ は全係数で多項式環。Mizomov の明示同型は[掲載論文](https://doi.org/10.1142/S0219498825502184)の著者要旨と Smith の Remark 3.26 で確認し、その個別計算を証明入力にしない。 |
| Walton–Wang–Yakimov, Proposition 2.12。[本文](https://arxiv.org/pdf/1802.06487) ／ Davies, Theorem 4.25。[本文](https://arxiv.org/pdf/1512.05717) ／ Chirvasitu–Smith (with Tomlin), Theorem 7.1。[本文](https://arxiv.org/pdf/1509.01634) | 楕円的 Sklyanin の平行移動の位数が有限なら PI 次数に等しい。無限位数のとき Klein 四元群の cocycle twist は点加群を楕円曲線と4点から20点に変える。単一自己同型の右 twist は各点加群を逆つきで移す。直線スキームの成分は4本の二次曲線と3本の楕円四次曲線。 |
| Hu–Mori, Proposition 3.12, Corollary 3.13, Theorem 3.21。[本文](https://arxiv.org/pdf/2302.04446) ／ Vancliff–Van Rompay–Willaert, Theorems 1.7, 2.1。[著者版](https://vancliff.utasites.cloud/R/finpts.pdf) ／ Stephenson–Vancliff, Theorem 4.6。[著者版](https://vancliff.utasites.cloud/R/ore.pdf) | 通常の graded Clifford quantum polynomial algebra の次数付き同型類は可換な二次完全交差の二次双対で既に分類されている。4変数の場合、正則列は4個、商の次元は $2^4=16$。普通の Clifford の点加群数は一般に20、有限のとき奇数かどうかを Ore 構造で判定できる。本稿は量子多項式トーラスの全係数について、三角積が全て $-1$ のとき、かつそのときに限り通常 Clifford の自己同型 twist になることを外積で証明した。通常同型で Clifford に属するトーラス点には $q_{ij}=-1$ が必要十分。 |
| He–Van Oystaeyen–Zhang, Theorems 5.3, 5.5, Corollary 5.4。[本文](https://arxiv.org/pdf/0906.1911) ／ Shen–Lu, Definition 1.2, Theorem 2.3, Lemma 2.5。[本文](https://arxiv.org/pdf/1504.06160) ／ Le Bruyn–Smith, Propositions 1–2。[著者版](https://sites.math.washington.edu/~smith/Research/Homog-sl2.pdf) | 中心正則な次数1元と可換3変数商を持つ代数は Sridharan 包絡代数の斉次化。$\nu(u)=u-\operatorname{tr}(\operatorname{ad}u)t$ は左 Ext twist の規約。2つの零先頭式 Calabi–Yau 正規形は HVZ の第1・5行である。第1行は homogenized $U(\mathfrak{sl}_2)$。係数変換は[主稿](../../papers/sections/as4-consequences.tex)、12本の関係と行列式は[検算コード](../../code/verify_sridharan_literature.py)。Sridharan 1961 の定義・PBW 定理は HVZ §5 と照合し、今回の PBW 基底は通常の Lie 代数の PBW から本文中で証明した。 |
| Vancliff–Van Rompay, Theorems 2.9, 2.14, 4.13。[著者版](https://vancliff.utasites.cloud/R/qq.pdf) ／ Shelton–Vancliff, Proposition 2.4, Theorems 2.5, 2.8, 3.10。[著者版](https://vancliff.utasites.cloud/R/qqrk3.pdf) | 階数4・3の二次曲面の twisted homogeneous coordinate ring への指定全射に基づく部分分類。点スキームが曲面をスキームとして真に含む場合に正則中心拡大から通常 twist で得られる。量子多項式トーラス上での全射を独立に判定した。必要な三角積条件は $+1$。これに加えて、対角自己同型が指定の曲面を保って指定の自己同型を誘導することが必要十分。 |
| Bauwens–Van den Bergh, §§2–3, Propositions 3.1–3.2。[著者版 PostScript](https://cantate.be/site/kristien.ps) ／ Van den Bergh, *Noncommutative quadrics*, Propositions 1.3, 6.6。[本文](https://arxiv.org/pdf/0807.3753) | 前者の一意性は、2生成元の3次元正則代数から制限される正規化自己同型を指定したときの拡大の一意性。後者は代数閉体・標数 $\ne2$ で、cubic 3次元正則 $\mathbb Z$-algebra の全てについて、その偶数成分を、4次元標準 Hilbert 級数の AS 正則代数の次数2正規正則元による商の付随 $\mathbb Z$-algebra として実現する。 |

BILN から派生した Pieter Belmans の[公開カタログ](https://4d-as.ncag.info/about/)も既知族の表示と文献の入口として照合した。中心化や商を指定して得る個別の族、および上記の2つの軌道包含から、未対応の全族や全成分の交わりを推定しない。関連する別の同値関係として、Mori–Ueyama の [Theorem 4.1](https://ems.press/content/serial-article-files/30862) は右 graded coherent AS 正則代数の tails を、標準双加群と ample pair・full geometric relative helix を備える圏によって特徴付ける。原稿の全対象に右 coherence を仮定する根拠としては用いない。

## Ingallsの中山スペクトルによる分類との比較

Colin Ingalls, *A classification of four-dimensional Koszul Artin–Schelter regular algebras whose Nakayama automorphism has distinct eigenvalues*, [arXiv:2612.06596v1](https://arxiv.org/abs/2612.06596v1), 2026-12-03, 69 pp. [一次HTML](https://arxiv.org/html/2612.06596v1)・[固定版PDF](https://arxiv.org/pdf/2612.06596v1)。12月9日の版履歴はv1のみであり、検索サイトの更新日は別版の根拠にしない。Theorems A, D、Conjecture B、Corollary C、Convention 2.2.2、Proposition 3.2.1、Theorem 13.1.1、§12、§14、Appendix Bを直接照合した。

| 比較点 | Ingalls v1 | 現行as4との関係 |
|---|---|---|
| 被覆の仮定 | Theorem Aは四生成元のKoszul AS正則**整域**。未完十九層 $\mathcal E$ と網羅性未認証三層 $\mathcal U$ を除く。 | domain・Noether・PBWを仮定せず、スカラー・重複固有値・単冪部分を含む指定Hilbert級数の全対象を扱う。二次性・Koszul性は入口の既知定理から従う。 |
| 相異なる固有値 | $\mathcal E\cup\mathcal U$ は全て重複固有値を持ち、Corollary Cは四固有値相異なる整域を覆う。 | 本稿の主要な追加範囲は、除外層を含む全係数被覆と正則性・全同型である。 |
| 中山の符号 | twisted rotationを固定する作用を $\eta$ とする。 | 同じ右巡回では $\eta=-\nu$。$\eta=-I$は本稿のCY層で、射影中山は一致する。 |
| 有限位数化 | Theorem 13.1.1は一般のKoszul AS正則代数で、位数の素因数を大域次元 $d$ の素因数に限る一自己同型twistを与える。ここにはdomain・Noether仮定を置かない。Proposition 3.2.1は標準単冪解除。 | 有限位数化自体やNoether仮定の除去だけを新規性としない。本稿の一様な射影位数四、七型・38参照、全許容係数と全同型を分けて比較する。 |
| 通常位数と射影位数 | 完了層の一般点に対する位数は1,2,4,8。Table 9の最小通常位数八の例がある。 | $\operatorname{diag}(\zeta_8,\zeta_8^3,\zeta_8^5,\zeta_8^7)^4=-I$なので射影位数は四。本稿との矛盾ではない。一般点の数値を全特殊値へ移さない。 |
| 必要条件スキーム | $\mathcal D_3$ は $\operatorname{Gr}(6,V^{\otimes2})$ 内の $\dim A_3\ge20$、すなわち $R\otimes V+V\otimes R$ の階数が44以下という45次小行列式スキーム。 | モジュライ稿の $\mathcal X_3$ と**同じスキーム**。周囲空間が違うことを数の違いの説明にしない。 |

数値と認証段階は次の通りである。

| 範囲 | 候補・極大族 | v1の正則性認証 |
|---|---|---|
| 完了した114層 | 387候補族（Galois共役をまとめて271）、83極大族（同61） | 81極大族の一般元が正則 |
| 未完・未認証層も含めた全一覧 | 83に $\mathcal U$ 由来7族と部分的な $\mathcal E$ 由来 $F_{84}$ を加えて91極大族 | 89族の一般元が正則、80族の一般元がNoether整域。$F_{71},F_{72}$の正則性は未認証 |

$\mathcal U$の三層では、表示された各素イデアル成分の標数零での検証と、分解が尽くすことの有限体上の検証を区別する。一般正則性のうちQGB/Oreによる63族は稠密開上で確認されるが、残る26族は非可算体上のvery general点による稠密性であり、一律に正則開集合を得たとはしない。九十一と本稿の二百七十七は対象範囲・認証が異なる。差を新成分数とはしない。本稿の277成分と全分類の全証明をこの文献調査で再監査したわけでもない。

### $F_{71},F_{72}$の明示同型と正則性

Appendix B、掲載p.62の十二関係を本研究の位数八孤立表示へ厳密同定した。$\rho$を原始十六乗根、$\zeta=\rho^2$とすると、$F_{71}$は $\mathrm A(\zeta^3)$ の $(a,b,c,d)\mapsto(x_3,x_2,\zeta x_1,x_4)$、$F_{72}$は $\mathrm B(\zeta^7)$ の $(a,b,c,d)\mapsto(x_1,\rho x_4,\zeta^3x_3,\rho^7x_2)$ である。関係変換行列の行列式は1と $-\rho^4$。

証明の正本は主稿の [INGALLS_F71_F72.tex](../proofs/INGALLS_F71_F72.tex)、AS入力はSの [SEMISIMPLE_EIGHTH_ROOT_ISOLATED_FILTRATIONS.tex](../proofs/SEMISIMPLE_EIGHTH_ROOT_ISOLATED_FILTRATIONS.tex)にある九コロンのKoszul filtrationである。全分類・277成分を入力にしない。[独立再計算](../../code/verify_ingalls_f71_f72.py)は $\mathbb Q[\rho]/(\rho^8+1)$ 上で関係六平面を照合し、元の表示から双対次元 $1,4,6,4,1,0$、完全対合、全九コロンを再構成する。$E_5=0$により高次数が全て消えるので、このコロン検査は全次数を尽くす。

本文の同型による証明・AIの独立照合・厳密計算はいずれも確認した。形式証明・人間の確認・外部査読は未実施である。結論は二正規形とその同型・自己同型twist像の正則性であり、Ingallsの一般正規形の記述と合わせてConjecture Bの二族の一般正則性部分に答える。Noether整域性、族閉包の全特殊点、$\mathcal U$の網羅性、$\mathcal E$全体、`st120_222_6`の極大性は解決していない。v1が未認証とする箇所への解答であることと、文献上の優先権が確定したことは区別する。

### Appendix B の六族と通常成分の対応

[モジュライ稿の命題 `prop:ingalls-component-comparison`](../../papers/as4-moduli.tex) は、Ingalls v1 Appendix B の六関係から、次の各行で通常の $\mathrm{GL}_4$ 飽和閉包の等号を示す。証明は各係数トーラス上の可逆な生成元変換と逆代入を与える。$F_2,F_4,F_5$ では平方根を選ぶ有限被覆を使う。閉包の等号から、族の境界で中山層や正則性が一定であるとはいえない。

| Ingalls | 本稿の通常成分 | 関係空間の次元 |
|---|---|---:|
| $F_1$ | 量子多項式 $Z_{\rm q}$ | 18 |
| $F_2$ | $Z_{0013}$ | 16 |
| $F_3$ | 単一平方項 $Y_{953}$ | 17 |
| $F_4$ | $E_{1,-1}$ | 15 |
| $F_5$ | $E_{-1,1}$ | 15 |
| $F_{10}$ | 二平方項 $Y_{1017}$ | 16 |

[厳密検算](../../code/verify_ingalls_component_charts.py)は原文の計36関係と本稿の表示を入力し、有理数体上の Laurent 係数で行列の各成分と行変換の可逆性を検証する。Ingalls Table 6 は、たとえば $F_2$ に AlgebraK・CentExtTypeS2、$F_3$ に AlgebraF1・OreExtTypeS1dash、$F_{10}$ に AlgebraF5 を置く。この帰属と上の等号は両立し、既知の部分族自体が成分全体を稠密に覆うかは別の主張である。原表の固有名 AlgebraF1 と Ingalls の番号 $F_1$ も異なる。[原表・六関係](https://arxiv.org/html/2612.06596v1)

$F_{71},F_{72}$ については、主稿の同定命題に続き、元の六関係から両者の射影自己同型群が $\mu_4$ であることを直接示した。従って一自己同型 twist で射影中山は変わらない。この結論は通常同型と一自己同型 twist に関するもので、一般の twisting system や Hopf cocycle による同値には及ばない。

### 既知族、開性、再現資産

§12・Table 6では $Q=F_{32}$、$V=F_{31}$ として一般点での非同型性が既に示されている。本稿のQ/V分離定理が追加する範囲は、全非零係数、特に中山固有値が衝突する $h^8=s^8=-1$ を含む点である。通常同型の分離を全twist非同値へ読み替えない。

三周期Oreの $A_1,A_2,A_3=F_{15}$ の対応は、$p^3=1$ の枝を保持する必要がある。本稿の可換基底の $A_2(p=1)$ はFourier変換で原始三乗根側の $A_1(p=\omega)$ に移り、スカラー作用側 $A_1(p=1)$ とは異なる。係数公式は[モジュライ稿](../../papers/as4-moduli.tex)、全27係数と巡回作用の検算は [verify_ore_literature_branch.py](../../code/verify_ore_literature_branch.py)にある。既存の二成分の相違を否定する同定ではない。

§14(4)の正則開性・Koszul性の有限次数判定という質問に対して、本稿の `thm:moduli-frobenius-koszul-open` は全分類からの可構成性を使う。独立した一般原理だけによる解決ではなく、数値的打切り次数も与えない。この依存はモジュライ稿へ明記した。

付随データは [ColinIngalls/ArtinSchelterRegular](https://github.com/ColinIngalls/ArtinSchelterRegular)、固定release `v1.0-dim4`、[DOI 10.5281/zenodo.24792643](https://doi.org/10.5281/zenodo.24792643)。MANIFEST、REPRODUCE、quick verifierの範囲を確認したが、外部の全stage B計算を再実行していない。確認に用いた一次本文と小さい入力式だけを採用し、外部データ一式は収録しない。文献表のIyer–Ingalls、Ingalls–Nookala、Ingalls–Pymの準備中原稿は、題名だけから結果・優先権を推測せず証明入力にしない。

## 全成分の被覆と既知族の対応

標準14641型での277は、通常の $\mathrm{GL}_4$ 基底変換で飽和した AS 関係六平面の被約閉包の成分数である。上界は、各成分の一般点の射影自己同型群で分け、有限群開では結果の代数を真の中山型に従って層別し、各層の全許容係数の像を既認定成分へ入れることで得る。下界は各成分の既約性・極大性・相異性による。特定の既知族の一般点がどの成分に属するかは、この大域的被覆を使ってなお個別の比較を要する。Sklyanin、Clifford、中央拡大、Ore 拡大、二重拡大などは既知の構成名を保ち、通常像の成分性・次元・被覆の証明を族の初出と区別する。[成分定理と表](../../papers/as4-moduli.tex)

内部の終端索引は中山の向きを区別した38行で、その係数表示の機械可読化は全抽出28・部分10・未着手0である。七つの未転記枝群は CY、符号二平面、負恒等、スカラー原始四乗根、原始四乗根二平面、十六乗根 A 型と C 型の低支持である。各枝群から分類稿の親定理または低支持の帰着先を引いている。同じ枝群を反対の向きから参照するため、部分行数と枝群数は異なる。91チャート・215検算点および固定した47ファイルの照合は、この転記と出典を検査する。全係数での AS 正則性と成分への包含の根拠は分類稿・モジュライ稿の定理にある。外部の公表族の各係数から277成分への対応表と、各結果の公表上の優先権は引き続き比較対象である。[向き付き索引](../CLASSIFICATION_ATLAS.csv)・[転記と七枝の原典](../moduli/terminal_atlas.json)

| 一次文献・確認箇所 | 確認した内容と本研究の関係 |
|---|---|
| Jun Zhang, *Artin-Schelter regular algebras, subalgebras, and pushouts*, Definition 1.2, Theorem 1.3(b) | type A は三元二次代数二つと二元三次部分代数の表示に先頭語を指定し、同定理 (b) は generic coefficients で四次元 AS 正則性を結論する。共有平方の二射影で使う底は生成次数 $1,1,2$ の量子多項式環で、次数一部分だけでは生成されない。今回の定理は左右階数二の基底と指数を仮定する。先行結果一般に対する優先権は未調査。[原論文 v2](https://arxiv.org/pdf/0712.2551v2) |
| E. De Negri–E. Sbarra, *On jet schemes of pfaffian ideals*, [arXiv:1901.09602v1](https://arxiv.org/abs/1901.09602v1), §2, Example 2.1, Theorem 3.6; DOI 10.1007/s13348-019-00242-9 | Pfaffian jet係数と5次行列からの15式は既知の一般構成。本研究固有の内容は、元Q15との可逆同定を与える巡回基底・単元恒等式と元Pfaffianによるrank0排除。一般係数の余次元・既約性を今回の特殊な線形代入に移さない。 |
| F. Jouve–F. Rodriguez-Villegas, *On the bilinear structure associated to Bezoutians*, [arXiv:1004.4208v3](https://arxiv.org/abs/1004.4208v3), Introduction, §2, Corollary 2.2(1) | 通常トレースに限らないFrobenius汎関数によるtransferと、体上の任意のモニック多項式の商のFrobenius構造。本稿の一般可換基礎環の三次の場合は、行列式−1の直接証明を保持する。 |
| J. McCullough–A. Seceleanu, *Quadratic Gorenstein algebras with many surprising properties*, [arXiv:2004.10237v2](https://arxiv.org/abs/2004.10237v2), Theorem 5.1と証明 | 任意の指定段階まで線形な解消を持つ非Koszul例の先行構成。余次元14・regularity3で、今回のHilbert級数(1+t)^4とは数値条件が異なる。 |
| Bhatoy–Ingalls–LaRoche–Nookala, [arXiv:2511.08390v1](https://arxiv.org/html/2511.08390v1), Question 2.12 / 2.13 | Question 2.12の固定Hilbert級数の存在質問に、既存独立稿のgraded symmetric例と現モジュライ稿の通常の対称例が対応する。Question 2.13は同じHilbert級数の全Frobenius代数についての有限判定の存在を問う。本文§2の標数零・代数閉の仮定と質問本文を照合した。有限終端atlasの可構成性とbar複体から、その存在を証明した（thm:moduli-frobenius-koszul-open）。数値的打切りは未決定。完全な書誌は references.tex と非Koszul原稿に保持。 |

上の参照箇所は一次本文を確認した。既存の同型例の網羅的探索、優先権、外部査読は未完了である。有限三次原稿は固定入力の定義と必要性の親定理を分け、元巡回核からQ15を得る旧全証明書が今回の監査外であることを明記する。

Jun Zhangの同論文 v2 のDefinition 5.1、Lemma 5.2、Corollary 5.3、Theorem 5.10、Lemma 8.1と、Introduction・§3の融合積の定義を照合した。§3は標準写像の単射性が自動ではないことを明記する。本研究では二次代数の実際の超平面部分代数を因子に取り、二次双対の独立な相互零積対が、適切な共通底による通常の融合積の必要十分条件となることを、関係の支持と普遍性から直接証明した。共通底に次数二生成元を許すこの認識を、同論文のtype Aの基底によらない正則性分類への回答とはしない。

三対一三次両族と負三重四次五行には、共通底の生成次数1,1,2、因子の三次元正則性、左右自由基底を全許容係数で与える。一方、非共有二平方の有限正則チャートは、$p=0$で通常融合積がなく、$p\ne0$では二つの超平面对が存在するが、因子の二次部分は八次元で、任意の共通底に対して左右とも非平坦である。具体的な証明は[認識と障害](../../papers/sections/as4-consequences.tex)と[構成](../../papers/sections/spectra-opening.tex)に置く。一般的な融合積構成は先行研究に属し、認識命題・これらの明示族・非平坦性の独立した新規性と優先権は未確認である。

Zhang–Zhang の Theorem 0.2(a,b) は Noetherian な proper $(3,1),(2,2)$ 二重次数付き代数について Ore 拡大・二重拡大を与える。本稿では四次トップの両端収縮から重み0001の全AS点を扱い、0011では純関係の階数条件から両側自由基底を証明する。0012の成分数は、二段目の斜導分の存在条件、全特殊化、関係空間の局所次元をさらに調べて得る。[一次資料](https://arxiv.org/abs/0712.2550)・[0012の証明](../proofs/MODULI_TORUS_0012.tex)

## 二対二層の十九次元成分の比較

Bhatoy–Ingalls–LaRoche–Nookala v1, Remark 5.14 と Bhatoy–Ingalls v1, §6 は、既知の族の比較と離散不変量を扱う。今回認定した像の閉包・次元・含有成分の一意性は現行稿の関係空間における主張であり、これらの表示自体の文献上の初出は確定していない。


Bhatoy–Ingalls–LaRoche–Nookala, [arXiv:2511.08390v1](https://arxiv.org/html/2511.08390v1), Remark 5.13・Table 7 の Central Extensions Twist 族には、独立な純対称関係 {x₄,x₃}, {x₁,x₃}, {x₂,x₃} がある。従ってそのGL4飽和像閉包は dim(R∩Sym²V)≥3 を満たす。一方、matching-axes源は全域で同次元2であり、新たに認定した十九次元成分Z_axはこの既知成分と異なる。一次本文と明示六関係を2026-12-03に確認した。この族の閉包は既存のZ_zbへ同定済みであり、成分数へ再加算しない。

Z_axの成分認定と、W_aの余次元2・唯一の包含先の証明は、現行原稿の `thm:moduli-matching-axes-component` に置く。横断源を既知S∞の正則点へ同定する包含と、重根二曲線の全係数変形は `prop:moduli-transverse-axes-infinity`、`prop:moduli-tangent-binary-infinity` に置く。これらの論証は本研究で記載・内部点検したものだが、全公表族との同型・twist同値の照合と成分認定の初出性は未確認である。

## 幾何的分類と既知の構成

Artin–Tate–Van den Bergh の *Some algebras associated to automorphisms of elliptic curves*（The Grothendieck Festschrift I, 1990, pp. 33–85）と *Modules over regular algebras of dimension 3*（Invent. Math. 106 (1991), 335–388）は、三次元正則代数を点加群・直線加群と射影的データに結び付けた基礎文献である。三生成元二次型では平面三次、二生成元三次型では $\mathbb P^1\times\mathbb P^1$ の二重次数 $(2,2)$ の因子が現れ、滑らかな楕円曲線だけに限定されない。1990 論文は冒頭 pp. 33–34、1991 論文は Introduction と §3 の一次本文を確認した。1990 論文の全定理本文は未取得なので未確認の定理番号を付さない。また1991 論文 §3 の大域次元四以下の domain 性の結果には Noether 仮定があり、本稿の入口にその結論を無条件で持ち込まない。[1990 冒頭](https://page-one.springer.com/pdf/preview/10.1007/978-0-8176-4574-8_3)・[1991 Introduction の一次スキャン OCR](https://gdz.sub.uni-goettingen.de/fulltext/PPN356556735_0106/00000341?_format=xml)・[1991 掲載版](https://doi.org/10.1007/BF01243916)

四次元 Sklyanin 代数について Smith–Stafford, Theorem 0.3 は、$\alpha+\beta+\gamma+\alpha\beta\gamma=0$ のパラメータ面から (0.2.2) の三本の退化直線を除いた全許容値で正則性、Hilbert 級数、Noether 整域性を示す。一般点だけの定理ではない。Levasseur–Smith, *Modules over the 4-dimensional Sklyanin algebra*（Bull. Soc. Math. France 121 (1993), 35–90）, Introduction、§1.1、§4 は、複素楕円曲線から得る場合に点加群を楕円曲線と四つの例外点、直線加群を割線と結び付ける。この幾何的記述を全退化パラメータへ拡張したとは扱わない。本稿の全対象被覆から点・直線スキームや incidence の全計算が自動的に従うわけでもない。[Smith–Stafford](https://www.numdam.org/item/CM_1992__83_3_259_0.pdf)・[Levasseur–Smith 本文](https://www.numdam.org/item/BSMF_1993__121_1_35_0.pdf)・[同 DOI](https://doi.org/10.24033/bsmf.2200)

二次曲面の twisted homogeneous coordinate ring への全射を備える部分分類は、Vancliff–Van Rompay の滑らかな二次曲面と Shelton–Vancliff の階数三の場合から、Chandler–Tran–Veerapen–Wang の階数二へ続く。前二論文の著者公開全文で、点スキームが曲面を真に含む場合の中心拡大への帰着（順に Theorems 2.9, 2.5）とスキーム構造の条件を確認した。後者の2026年11月2日 v2 本文では、点スキームが二次曲面を真に含む場合を Theorems 3.8, 3.10 が扱う。点スキームが二次曲面と等しい場合の Theorem 4.2 は、自己同型が二つの平面をそれぞれ保つという追加条件を置き、直前の段落も全自己同型を分類していないと明記する。本稿はこのような全射を分類の仮定にしない。[Vancliff–Van Rompay](https://doi.org/10.1006/jabr.1997.7077)・[Shelton–Vancliff](https://doi.org/10.1080/00927879908826599)・[Chandler–Tran–Veerapen–Wang v2](https://arxiv.org/html/2406.12737v2)

最近の具体例として Goetz–Kirkman–Moore–Vashaw, *Some Artin–Schelter regular algebras from dual reflection groups and their geometry* は、二つの位数16の群に関係する三代数 $R,S,T$ の正則性と点・直線スキームを調べる（Proposition 3.1.1、Theorem 3.2.8、§4）。2026年4月28日の J. Noncommut. Geom. オンライン刊行も確認した。これは具体的な構成と幾何の研究で、全四生成元代数の被覆定理ではない。[一次本文](https://arxiv.org/pdf/2410.08959)・[掲載版 DOI](https://doi.org/10.4171/JNCG/658)

関連する計算・幾何の最近の四論文も2026-12-09に一次本文を照合した。いずれも指定された既知構成を解析するもので、全AS4の有限終端・全同型分類を与えるものではない。著者の全計算を再実行したという記録ではない。

| 一次資料と確認箇所 | 内容と本稿での位置 |
|---|---|
| Karol Herrera, Sebastián Higuera, Andrés Rubiano, *Finite Gröbner–Shirshov bases for double extension regular algebras of type (14641)*, [arXiv:2509.05583v1](https://arxiv.org/html/2509.05583v1), 2025-09-06, §4, Tables 1–4 | Zhang–Zhangの既知二重拡大のうち十二族について指定語順で有限GS基底・PBW基底を計算する。全対象のその十二族への帰着ではない。今回composition全体を再計算していないので、既存の正則性証明を置き換える入力にはしない。 |
| Ian C. Lim, José E. Lozano, Anthony Mastriania IV, Michaela Vancliff, *The one-dimensional nonreduced line scheme of two families of quadratic quantum $\mathbb P^3$s*, Int. Electron. J. Algebra **39** (2026), 1–20, [DOI 10.24330/ieja.1643942](https://doi.org/10.24330/ieja.1643942), [本文](https://ieja.net/files/papers/accepted-papers/4524-doi.pdf), Proposition 1.3, Theorems 1.4, 3.1, 3.5 | 二つの既知Ore族の非被約line schemeを計算する。三次元部分代数のpoint schemeからの埋込みには、四次元側のquadratic Auslander-regular・Cohen–Macaulay等の仮定を置く。本稿の全対象へその追加条件を黙って適用しない。 |
| José E. Lozano, Michaela Vancliff, *The point scheme of quadratic algebras that are Ore extensions of a twist of the polynomial ring*, Beitr. Algebra Geom., online 2026-09-23, [DOI・本文 10.1007/s13366-026-00867-5](https://link.springer.com/article/10.1007/s13366-026-00867-5), Theorems 3.10, 4.1 | 多項式環の一自己同型twistを基底とし、次数付き自己同型と次数一斜導分によるOre拡大のpoint schemeを扱う。四変数の場合は高々三つの三次式で記述する。任意のAS4にそのOre構造があるとは結論しない。確定巻頁は未確認なので補わない。 |
| Andrés Rubiano, *Ozone groups and fixed rings of double Ore extensions*, [arXiv:2611.17476v1](https://arxiv.org/html/2611.17476v1), 2026-11-12, Theorems 3.2, 3.6, 4.2–4.5 | 既知K族の全非零係数の中心、O族の $h_0\ne0,f\ne0,1$ の中心と、指定PI領域の中心を各点で固定する自己同型群・固定環を計算する。Oの群計算には奇数位数等の範囲がある。本稿の既知O切片の後続比較であり、一般Zhang twistによる中心やPI次数の保存を主張しない。 |

### 対角中山、量子多項式、二項関係、関係の幾何

- Ian Caines, *New examples of four dimensional AS-regular algebras*, MIT PhD thesis (2005), Chapter 4, pp. 43–47. Lemma 4.0.7 と Corollary 4.0.8 は単項式関係・指数増大を除き、Lemma 4.0.9 は三次元の拡大によって可変スペクトルを実現する。Proposition 4.0.10 は $Q$ の候補を与える。ここでの $Q=\eta^{-1}=-\nu^{-1}$ について十個の孤立候補と五つの可変族が残る。同じ $Q$ の上の許容ポテンシャルは別途決定する必要がある。なお Chapter 3 の特殊代数 $A'$ の次数付き自己同型はスカラーに限られる（Proposition 3.4.3 の証明）。射影中山が非自明な $F_{71},F_{72}$ の正則性をこの例からは導けない。[MIT 学位論文](https://hdl.handle.net/1721.1/31161)・[Ingalls §1.4](https://arxiv.org/html/2612.06596v1)
- Vitória v3, Lemma 2.3, Theorem 2.5, Remark 2.6 と Gaddis v2, Theorem 2.4 は、量子多項式環の全係数で通常同型を係数行列の置換で判定する。Vitória の $\omega_{ij}$ は本稿の $q_{ij}^{-1}$ なので、右対角 twist の倍率は本稿では $d_j/d_i$ となる。三角形の積は次数付き加群圏の比較に用いられる。Belmans–De Laet–Le Bruyn, Theorem 1 は $\mathbb C$ 上の**被約**点多様体を定める方程式を与える。Jensen–Shepler, §6 Table 3 は同型類の個数ではなく四変数で生じる次数付き自己同型群を記載する。[Vitória](https://arxiv.org/pdf/1001.4400)・[Gaddis](https://arxiv.org/pdf/1605.08711)・[Belmans–De Laet–Le Bruyn](https://arxiv.org/pdf/1509.07312)・[Jensen–Shepler v2](https://arxiv.org/html/2511.17802v2)
- Gateva-Ivanova, Definition 2.7, Theorem 1.2 により、四文字の非退化な square-free quantum binomial algebra では $\dim A_3=20$ と PBW AS 正則性が同値になる。Bhatoy v1 Examples 13–15 はすべてこれに該当する。条件は六つの二項関係の係数だけでなく、単項式の支持と左右の置換に課される。[原論文](https://arxiv.org/pdf/1011.6520)・[Bhatoy の表示](https://arxiv.org/html/2611.03989v1)
- Shelton–Vancliff, Theorem 4.1 は零次元の埋込スキーム $\Gamma_R$ から $R$ を復元する。Vancliff–Van Rompay–Willaert, Definition 3.1, Lemmas 3.2–3.3 の $A(q,\lambda)$ は $q^4=1$, $q\ne1$, $\lambda\ne0$ で一つの閉点しか持たない具体例である。他方、Tran–Vancliff, Theorems 3.3, 3.5, Corollary 3.6 の階数二の二次曲面の例では、二因子への埋め込みを残しても復元できない。Chirvasitu–Smith–Vancliff, Theorem 2.1 の $X_R\subset\mathrm{Gr}(2,V)$ は別の不変量である。$\dim X_R=1$ の領域で平坦、標数 $\ne2$ でその Plücker 次数は20であり、AS 関係閉包の成分数とは異なる量を測る。[Shelton–Vancliff](https://doi.org/10.1112/S0024610702003186)・[Vancliff–Van Rompay–Willaert 著者版](https://bpb-us-e1.wpmucdn.com/websites.uta.edu/dist/0/5123/files/2022/10/finpts.pdf)・[Tran–Vancliff](https://doi.org/10.1090/conm/801/16040)・[Chirvasitu–Smith–Vancliff](https://arxiv.org/pdf/1512.03954)
- Shelton–Tingey, Theorem 1.2 は Koszul 代数を正規正則な次数二の元で割ると Koszul 性が保たれることを証明している。本稿の補題 `lem:koszul-regular-quadric-descent` と同じ向きであり、個々の族で正規性・正則性を確認する仕事は残る。また Chirvasitu–Kanda–Smith, Lemma 3.16 は $m$-Koszul AS 正則代数の twisted superpotential 直線上の作用倍率を homological determinant と同定する。本稿が Mori–Smith の公式で用いる正規化をこちらからも確認できる。[Shelton–Tingey](https://doi.org/10.1006/jabr.2001.8781)・[Chirvasitu–Kanda–Smith](https://doi.org/10.1090/tran7672)

## CY 層の正則性を用いる箇所

- Bergman, *The Diamond Lemma for Ring Theory*, Theorem 1.2（掲載版 pp. 181–182）で、両側の積と両立し無限降鎖を持たない語順序のもと、包含と重なりの曖昧さがすべて解消すると既約語が商の基底になることを照合した。二平方追加型 (E1) の $B_d$ では、全次数、$d$ 以外の文字数、固定語順の辞書式の順に比較する。各段は左右の連接で保たれ、固定次数の語は有限である。六つの異なる降順二文字が先頭なので、包含はなく、二通りの還元がある最小の語は相異なる三文字の降順語4個に尽きる。パラメータ全域で四つの差を零にし、先頭係数を単元に保つ理由がここにある。著者の訂正リストで定理直前の記号および直前の補題の帰納法についての追記も照合した。[掲載論文](https://jthartwig.net/F20-699/papers/Bergman-1978.pdf)・[著者の訂正](https://math.berkeley.edu/~gbergman/papers/updates/diamond.html)

- S. B. Priddy, *Koszul resolutions*, p. 51, §5.1 と Theorem 5.3 を照合した。斉次二次代数において既約語が基底で、その語を隣接二文字の許容性で判定でき、非許容な積の書き換えがすべてラベル順の片側に進むとき、長さで次数を付けた cobar 複体の対角外のコホモロジーは消える。一例は二交換子・非共有 Segre の二孤立型である。固定次数で生成元の辞書順を逆にすれば、原論文の「ラベルが増加」と主稿の「還元で減少」が対応する。これで、重なり解消から単項式基底を与える Bergman の定理と、基底から線型解消を導く Priddy の定理の両方に仮定を対応させた。[掲載論文 §5](https://www.ams.org/tran/1970-152-01/S0002-9947-1970-0265437-8/S0002-9947-1970-0265437-8.pdf)

- D. Piontkovski, *Noncommutative Koszul filtrations*, pp. 7–8 の Definition 4 と Proposition 2.1 を照合した。$I=J+xR$ に対して $(J:x)=\{r:xr\in J\}$ を取る右側の規約で、線型生成された右イデアルの族に $0,R_+$ が属し、各段の colon が同じ族に戻ることが仮定である。命題の二重帰納法により各イデアルの線型解消が従う。$22,211$ の証明では個々の colon と Frobenius 対合の非退化性を別々に計算している。[原論文](https://arxiv.org/pdf/math/0301233)
- Shen–Guo, *Nakayama automorphisms of graded Ore extensions of Koszul Artin–Schelter regular algebras*, v2 §3（pp. 11–12）と (2.6) の最小解消を用いる。次数一変数の次数付き Ore 拡大では Koszul AS 正則性が保たれ、次元が一つ増える。$\mathcal F_h$ では六関係による PBW 基底から各段の自己同型性を確かめる。位数16の (OS1)、(RO2)–(RO4) でも、次数零の自己同型と次数一の斜導分が元関係を保つことを個別に確認する。[原論文](https://arxiv.org/pdf/2007.10197v2)
- Smith–Stafford, *Regularity of the four dimensional Sklyanin algebra*, p. 260 の (0.2.1)、(0.2.2)、Theorem 0.3 の版面を照合した。四単点 $\mathcal S_{\lambda,t}$ の除外集合は順序を持つ三本の直線であり、個々の係数が $\pm1$ でも定理が適用できる点がある。Noether 性・正則性・Hilbert 級数に主稿の解消補題を適用して特殊点も含む Koszul 性を得る。[一次資料](https://www.numdam.org/item/CM_1992__83_3_259_0/)

負恒等・階数五の四平面にも Piontkovski §2, Def. 4 と Prop. 2.1 を適用した。原論文の証明はホモロジー次数と各イデアルの最小生成元数の二重帰納で、族全体の有限性や各点が相異なることを仮定しない。原稿は Frobenius 完全対合と左右の乗法階数から、次数一から四の各成分で $(0:v)$ と相手の直線が生成する右イデアルの一致を示す。従って二つの点が同じになる単一平方・例外射影でも右 colon の規約を保ったまま使える。[原論文 pp. 7–8](https://arxiv.org/pdf/math/0301233)・[四平面の証明](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_KOSZUL.tex)

同じDefinition 4・Proposition 2.1とQuestion 7.3を照合し、無限なイデアル族を許す判定とTorの二重帰納は既知の結果として扱う。現行の[二対合補題](../proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex)で独立に導く部分は、六つの全次数コロン等式と二つの完全対合から、Hilbert級数の四つの連立式で全超平面コロンを決め、判定用のイデアル族を構成することである。このKoszul判定にはFrobenius性・中山条件を仮定せず、元代数のAS正則性への復元で有限Frobenius性を別途用いる。無限族を許すというだけの新規性を主張しない。

### Clifford 型と訂正版の基点条件

Cassidy–Vancliff, *Generalizations of graded Clifford algebras and of complete intersections*（J. London Math. Soc. 81 (2010), 91–112）, Theorem 1.1 は通常の可換二次形式系の基点不存在から graded Clifford 代数の正則性を判定する。skew Clifford の Theorem 4.2 は normalizing かつ base-point-free の二次形式系を用いるが、後者は2014年訂正の Definition 2、Proposition 10、Corollary 11 に従い、point module と fat point module の両方を排除する意味で読む。旧 Proposition 3.5／Corollary 3.6 の point module だけによる判定は使わない。通常の Theorem 1.1 が影響を受けない理由は訂正 Remark 8 にある。本稿の Clifford–Ore 共通式でも、この既知の構成原理と終端代表として採る係数条件を区別し、全対象が Clifford 型であるとは主張しない。[2010 本文](https://bpb-us-e1.wpmucdn.com/websites.uta.edu/dist/0/5123/files/2022/10/scliff.pdf)・[2014 訂正本文](https://bpb-us-e1.wpmucdn.com/websites.uta.edu/dist/0/5123/files/2022/10/scliff-cor.pdf)・[訂正 DOI](https://doi.org/10.1112/jlms/jdu030)

### 三生成元の四次判定と四次元への中心拡大

- Iyudu–Shkarin, *Potential algebras with few generators*, v1 の Theorem 1.6 の表（p. 5）を、三交換子 $\alpha$ 型の中心商に用いる。三生成元、三次の通常の巡回ポテンシャル、収縮階数3を仮定する。P1–P8 はすべて Koszul で Hilbert 級数 $(1-t)^{-3}$、P9、P10–P13、P14 の掲載有理式から次数4はそれぞれ17、24、21になる。P15–P18 は退化している。従って次数4の次元15は、これらの仮定の下で P1–P8 をちょうど選ぶ。$\alpha$ 型の通常巡回の場合には同論文の非ポテンシャルねじれ型の表を追加する必要はない。[原論文 Theorem 1.6](https://arxiv.org/pdf/1806.06829v1)
  節点と割線の除外値では、三収縮の階数3と次数4の次元17、21から、それぞれ表の P9、P14 を特定できる。三角形の三つの零関係は $(x,y,z)=(b,d,c)$ と取ると P12、尖点の $\gamma=0$ では $(x,y,z)=(d,b,c)$ と取ると P10 の三関係そのものになる。P10 と P12 は同じ Hilbert 級数を持つため、両者の照合には関係式も用いた。
- 四独立基点の六反復で現れる $B_\omega,B_{\omega^2}$ の三関係を Theorem 1.7 の T14, T15 と一行ずつ照合した。原論文は $\theta$ を原始三乗根とし、二行は $\theta$ と $\theta^2$ の交換で対応する。両行で Koszul / PBW / Exact は Y/N/Y、級数は $(1-t)^{-3}$。Lemma 7.2 の有限 Gröbner 基底は高次関係も使う。主稿でこの三生成元部分の正則性に用いるのは Koszul 性と非退化な三次トップであり、さらに明示した自己同型による Ore 拡大が四生成元の $E_\theta$ を与える。[原論文 Theorem 1.7、Lemma 7.2](https://arxiv.org/pdf/1806.06829v1)・[六反復二型](../proofs/SCALAR_QUARTER_ZERO_COMMUTATOR_EXCEPTIONAL_TYPE_E.tex)

- 四独立基点の九・十反復族で用いる二生成元の三次部分代数について、Iyudu–Shkarin v1, Theorem 1.9 の T31 と Lemma 6.2、右加群の複体 (1.2) を照合した。表の第二関係は $-ix^3-yx^2+iy^2x+y^3$ で、T32 とは $i$ の符号が異なる。T31 の七つの先頭語、級数 $(1+t)^{-1}(1-t)^{-3}$、複体の完全性が原典の結論である。微分の次数 $1,2,1$ と二生成元から右解消のシフトは $0,1,3,4$。主稿では普遍環上の語の逆転と係数共役で左解消と右平坦性を得てから特殊化し、四次元代数自体の Koszul 性は環の変更のスペクトル系列で証明する。[原論文、式 (1.2)、T31、Lemma 6.2](https://arxiv.org/pdf/1806.06829v1)・[主稿の適用](../proofs/SCALAR_QUARTER_CUBIC_EXTENSION_REGULARITY.tex)

- 三次商 (CH5) については Iyudu–Shkarin v1 の §1 の定義と Theorems 1.6–1.7 の両表（pp. 5–7）を照合した。体は代数閉で標数は2、3以外。左右の三つの偏微分の張る空間の一致が原典の twisted potential の定義であり、各側の階数3が非退化性を与える。P1–P8 と T1–T18 はすべて Koszul で級数 $(1-t)^{-3}$。P9–P14 と T19–T21 の三種類の級数には $0<t<1$ に極があり、多項式増大に反する。P15–P18 と T22–T23 は三つの独立な関係を持たない。この適用には商の Hilbert 級数や domain 性を先に仮定する必要がない。[原論文の両表](https://arxiv.org/pdf/1806.06829v1) 局所二重点の三元基礎でも同じ二表を適用する。左右収縮は同一の三次元関係空間の基底をなし、C 型の成長条件は二つの次数二の正規元を順に除いた商からの係数上界で得る。

- Le Bruyn–Smith–Van den Bergh, *Central extensions of three dimensional Artin–Schelter regular algebras*, 掲載版 p. 174 の 1-regular の定義、pp. 179–180 の Theorem 2.6(5) と Corollary 2.7 を照合した。一次の正規元は次数0、1で左右単射であり、正規化を与える自己同型が存在することが仮定である。$\alpha$ 型の中心元では恒等自己同型を取り、次数1の単射性は純粋二次式の独立性と三つの中心関係から得られる。四次トップの左収縮が商の三次ポテンシャルを持ち上げることが、三次交差空間の全射という条件に対応する。この順で全次数の正則性と Koszul 性が従い、系の商の AS 正則性と級数の仮定も満たされる。[掲載論文](https://sites.math.washington.edu/~smith/Research/Central-extns.pdf)
  同論文 Definition 3.1.1 と §3.2 の中心拡大の分類は、固定した商への全射を含む対の同値を扱う。その写像を忘れた代数自体の全同型分類と同一視しない。Iyudu–Shkarin の上記三生成元分類も、四生成元の四次 twisted potential 全体の分類ではない。[中心拡大の DOI](https://doi.org/10.1007/PL00004532)・[potential 分類の DOI](https://doi.org/10.1017/S0017089520000233)
  Iyudu–Shkarin の正則な行 P1–P8、T1–T18 の係数域は、両表の Exceptions にある有限個の多項式条件で指定される。Lemma 7.2 は T1–T18 の全許容値で Koszul 性・完全性・級数を証明する。一般の三次元 AS 正則基礎代数を有限型の係数域に戻す場合は、AS 正則性から twisted potential 表示を得る構造定理と、この二つの表を合わせて引用する。
- Artebani–Dolgachev, *The Hesse pencil of plane cubic curves*, v3 §2, p. 3 を、本稿で用いる標数零の代数閉体で照合した。滑らかな平面三次の Hessian との交わりが九変曲点となるので、非共線な三変曲点を選べる。三辺上の変曲点は三頂点と各辺の追加一点以下なので計六点以下で、辺の外に第四点がある。したがって順序付き変曲点枠の列挙に全射影同型が含まれる。曲線の式と体積係数の一致は各枠で別に判定する。[原論文 §2](https://arxiv.org/pdf/math/0611590v3)

### 発散零二次導分と平面葉層

Campillo–Olivares の §1、pp. 105–106 は代数閉体で、次数 $r\ge2$ の葉層の孤立特異スキームを別の同次数の葉層の零スキームが含めば両者が一致するという既知結果を明記する。Euler 列 (1.3) に続く次数公式は $n=r=2$ で $1+2+4=7$ を与える。Pantaleón-Mondragón–Martín del Campo の Theorem 3.3 と Algorithm 1 は複素平面上で、一次関係の列の成分が一次式の三次元空間を張ることを Euler 条件と結び付ける。主稿では $X,q$ が関係加群の基底になることを直接証明し、$\operatorname{div}(\ell X)=4\ell$ により Euler ベクトル場方向の曖昧さを除いてから Ore 代数の実際の同型へ戻す。[Campillo–Olivares](https://www.journalofsingularities.com/volume18/campillo-olivares.pdf)・[Euler–Betti 原論文](https://arxiv.org/pdf/2303.17698v1)

Cerveau–Déserti–Garba Belko–Meziani の Théorème 1 の四つのアフィン1形式を展開し、主稿が斉次化する $\omega_1,\ldots,\omega_4$ と照合した。Proposition 2.1 にある第二型の $-\alpha(\alpha+2)x-2\alpha y+z$、第三型の符号と平行移動、第四型の三乗根の行列は、主稿の $H_2,H_3,H_4$ を転置して得る射影行列と合う。分類の基礎体は原典では複素数である。主稿の体への移行には有限生成体への降下を使う。[原論文 v6](https://arxiv.org/pdf/0902.0877v6)

### 定数階数の楕円曲線型で使う次数の閾値

Polishchuk v1 の Convention、Proposition 2.3(i)、Theorem 2.4(a),(c) を照合した。主稿の分岐四点の二重被覆は滑らかで連結な種数一曲線を与える。構造層は安定で、次数 $4n$ の直線束は $n>0$ で構造層と非同型、切断を持つ。テンソルと引戻しの自己同値について $N=2$、$M=4$ であり、(a) の $M\ge N+1$ による次数一生成と、(c) の $M\ge N+2$ による Koszul 性をそれぞれ使える。(c) では等号である。原典は §2.1 を除き任意の基礎体を許す。四つの生成元のグラフ関係と、両代数の全正次数での次元 $4n$ は主稿が別に示す。[Polishchuk 原論文](https://arxiv.org/pdf/math/0212306v1)

### 被約一点の Hesse 分裂族

Iyudu–Shkarin v2, Theorem 1.1（PDF 4頁）では、三次元 Sklyanin 代数 $Q_{p,q,r}$ は全係数で Koszul であり、多項式環の Hilbert 級数を持つのは少なくとも二係数が非零で三つの立方が全て等しくないときである。ここで $r=1$ と置く。$p^3=q^3=1$ で $p\ne q$ の対は残る三乗根の負が $p+q$ となり、$(p+q)^3=-1$ で初めから Hesse の滑らかな領域外である。従って領域内で除くのは $(0,0)$ と三つの対角点に限る。三次元基底を四次元へ移す分裂 twist、非分裂の導分と群の計算は原稿の証明を用いる。[原論文](https://arxiv.org/pdf/1601.00564v2)・[原稿への適用](../proofs/SCALAR_QUARTER_ONEPOINT_HESSE_COMPLETE.tex)

### 正規二次列による Koszul 性の下降

Cassidy–Shelton v1 §6, p. 20, (6.1) で正規正則元の商に対する二行のスペクトル系列と長完全列を確認した。次数2の元で割る場合、$E^{p-2}(B)(2)\to E^p(B)\to E^p(A)$ の外側は、帰納法と $A$ の Koszul 性により同じ内部次数に集中する。Goetz v3, Proposition 3.5 の仮定「1-regular」は $A_1$ における左右乗算の単射性であり、双対側の正規化は $(\phi^{-1})^*$ となる。2026-12-03改訂のv3とv2を照合し、Propositions 3.4–3.6の命題・証明、Definition 3.7、Corollary 3.8が一致することを確認した。§§4–5のfull faithfulness等の強化は、この入力を変えない。主稿の (FG10) では初めに原側の全次数で正規正則性を証明し、双対元の正規性を得てから、双対側の全次数の正則性を Hilbert 級数で別途示す。この順序で (FG6) の全許容値に下降補題を適用できる。[Cassidy–Shelton](https://arxiv.org/pdf/0704.3752)・[Goetz v3](https://arxiv.org/html/2606.10146v3)

負恒等二交換子の巡回割線でも Cassidy–Shelton v1, §6 (6.1) の $d=2$ を用いる。曲線上で正規元の乗法を因子への制限列と同定し、各成分上の非零性と貼合せを確認してから商の Koszul 性へ降りる。負恒等零交換子・階数三で残る三元商については、Iyudu–Shkarin v1, Theorems 1.6–1.7 の巡回・ねじれの区別、三収縮の独立性、表の級数の四次係数を照合した。零化元対や $B_4=15$ を各四元表示から導く部分は原稿で別途必要である。[Cassidy–Shelton §6](https://arxiv.org/pdf/0704.3752v1)・[Iyudu–Shkarin §1](https://arxiv.org/pdf/1806.06829v1)・[巡回割線](../proofs/SCALAR_MINUS_TWO_EVEN_SECANT_CYCLIC_COMPLETE.tex)・[三元商](../proofs/SCALAR_MINUS_ZERO_RANK_THREE_SEMISIMPLE_TERNARY_CORE.tex)

Jara–López Peña–Ştefan, *Koszul pairs and applications*, v3, §4.1 と Cor. 4.19 では、二つの Koszul 環の間の可逆な graded twisting map を仮定する。§4.1 の写像は二因子の個別の次数を保存する。負恒等・最大混合階数の二重次数 $(2,2)$ の極限では、二通りの積がともに十六次元空間への同型で、この合成による交換が二重次数を保つ。積の結合律が原典の (4.1), (4.2) を与える。上位四次を戻す段は各次数で局所自由な bar 複体による別の議論である。[原論文 §4.1, Cor. 4.19](https://arxiv.org/pdf/1011.4243v3)・[適用箇所](../proofs/SCALAR_MINUS_ZERO_CYCLIC_MIXED.tex)

三重八乗根では Iyudu–Shkarin v1, Theorem 1.7 の T1, T2, T5, T9, T11 と T12/T13 の六種の表示から、三次トップのねじりの $-a^2$ 固有空間を取る。T12/T13 の最後の関係は $zy\pm i yz=0$。Lemma 7.2 の固有値一覧は T8 を列挙しないが、Theorem 1.7 の T8 の係数で左右の九行三列の収縮を取れば、主稿の規約で $x\mapsto x-y$、$y\mapsto y$、$z\mapsto z$ となる。この計算は T8 の全許容係数に共通である。原典の Lemma 7.2 は残る正則な型の Koszul 性にも用い、二次元固有空間内の軌道と四次元拡大の安定化群は元の関係式で決める。[原論文 Theorem 1.7, Lemma 7.2](https://arxiv.org/pdf/1806.06829v1)・[適用箇所](../proofs/TRIPLE31_EIGHTH_ORBITS.tex)

### 二重拡大の範囲と二族 Q、V の比較

Zhang–Zhang v1, Theorem 0.1 は四つの次数一元で生成される二次元 AS 正則代数上の二重拡大を扱う。(c) の二十六族は、三次元 AS 正則代数の Ore 拡大と同型でない場合に、導分と付加項を零にした trimmed double extension を含む。Theorem 0.2 の仮定には Noether 性と次数一部分の非自明な二重次数分解があり、分解次元が 2+2 なら trimmed double extension、1+3 なら Ore 拡大を得る。本稿の全体定理はこれら二つを入力仮定に課さない。[原論文 Theorems 0.1–0.2](https://arxiv.org/pdf/0712.2550v1)

Cao–Shen–Wang, *Nakayama automorphisms of graded double Ore extensions of Koszul AS-regular algebras with nontrivial skew derivations*（J. Algebra 693 (2026), 403–449）は、Koszul AS 正則な基礎代数、零の tail、非零を許す skew derivation の下で、最小解消・Koszul 性・divergence による中山公式・twisted superpotential を与える（Theorem 2.12、Corollary 2.13、Theorems 3.6, 3.8）。指定された拡大構造からの計算原理であって、その構造を仮定しない全代数の被覆結果ではない。Zhang–Zhang の26という数も拡大データの数で、本稿の38の向き付き終端参照の数とは比較しない。[一次本文](https://arxiv.org/pdf/2507.15252)・[掲載版 DOI](https://doi.org/10.1016/j.jalgebra.2026.01.009)

Gómez–Venegas v1（2026年11月25日）の §5.2 と §8.2 を、主稿の二族の六つの関係式と照合した。基礎体は標数零の代数閉体、四つの混合関係の係数が共通の非零パラメータである。Proposition 5.4 の PI 条件は両族ともパラメータが一の冪根であること。Theorem 8.4 は同じ $h$ で両族とも PI 次数 $4\operatorname{ord}(h^2)$ を与える。同じ $h$ に対するこの一致も踏まえ、主稿の族間非同型では中山固有空間上の積から、独立に選んだ任意の $h,s$ に対し両族を分離する。[原論文 §§5.2, 8.2](https://arxiv.org/pdf/2611.34374v1)

Rubiano v1（2026年1月26日）の Theorem 3.7(2), Table 2 は、付録の規格化した二族について中心**部分代数**を記載し、V の行に $x_2$ を含む。四つの混合関係を主稿の $s=1$ と照合した。一方 Q では二つの反交換平面と二重次数により全 $h$ で次数一中心が零。V で $[x_3,Ax_1+Bx_2]$ の係数を比較すると $A=0,(s-1)B=0$ であり、$s=1$ が一次元、それ以外は零になる。従って $s=1$ の分離には先行文献から既に読み取れる部分がある。$s\ne1$ も被覆する比較は主稿の中山固有空間上の積による。[Rubiano 原論文](https://arxiv.org/pdf/2601.18928v1)

Belmans のデータ集で `ore-q`, `ore-v` の六関係と次数一行列を照合した（`data.yaml` 2026年11月30日取得、SHA-256 `953e8fdaa7c7d718480109d093894c8e34a1053e9a47c4a7ab5cdd517a08aac0`）。両者の一般パラメータの一次中心は表でも零。データの次数一行列と主稿の行列の積は両順序で恒等である。同サイトの Nakayama automorphism の解説は `homological_det` を $A_1$ 上の行列式としており、Q,V では $-1$。一方、Mori–Smith Theorem 3.3 のトップ直線への作用は、主稿の巡回式を四回施せば $+1$ である。この差は逆行列の選択を入れ替えても残る。[元データ](https://4d-as.ncag.info/data.yaml)・[解説の固定版](https://github.com/pbelmans/4d-as/blob/3b5191d9413b05efab235405701d65983cae2577/content/explained/nakayama-automorphism.md)・[Mori–Smith](https://arxiv.org/pdf/1502.06015)

## 入口の仮定と既知の解消型

**自明加群の有限階数の有限自由解消は独立の追加仮定ではない。** Mori–Smith, *m-Koszul Artin–Schelter regular algebras*, Proposition 2.1 は連結次数付き AS 正則代数にこの有限性を保証する。同論文の Definition 1.1.2 に Noether 性・有限 GK 次元の仮定はない。Lu–Palmieri–Wu–Zhang, *Regular algebras of dimension 4 and their A∞-Ext-algebras*, Lemma 1.1 も AS1（有限大域次元）と AS2（Gorenstein 条件）から有限性を記す。従って現行の連結局所有限・次数一生成・両側 AS-Gorenstein・大域次元四という設定で、有限型最小解消を別に要求する必要はない。[Mori–Smith §2.1](https://arxiv.org/pdf/1502.06015v1)・[LPWZ 著者公開版 §1](https://sites.math.washington.edu/~palmieri/Papers/hiext.pdf)

同じ LPWZ 著者公開版 Proposition 1.4(c) は、次数一生成・大域次元四の AS 正則代数について「整域または GK 次元が三以上」を仮定し、最小四生成の場合に六つの二次関係と線型 14641 解消を与える。本稿では累積 Hilbert 関数が $\binom{n+4}{4}$ なので後者を満たし、二次性・Koszul 性は既知の結論である。自己完結した短い解消証明の役割は、後続に必要な左右の次数を明示することにある。別の分類結果である同論文 Theorem A は、二生成・noetherian・$(m_2,m_3)$-generic を仮定し、四生成元全体の分類ではない。[著者公開版](https://sites.math.washington.edu/~palmieri/Papers/hiext.pdf)・[掲載版 DOI](https://doi.org/10.1215/S0012-7094-07-13734-7)

LPWZ Theorem B の二生成元分類には Noether 性と proper $\mathbb Z^2$-grading がある。仮定は旧 arXiv v1 から推測せず、上記著者公開改訂版で確認した。Rogalski–Zhang, *Regular algebras of dimension 4 with 3 generators*（Contemp. Math. 562 (2012), 221–241）, Theorem 0.1 は、三生成元の AS 正則**整域**で proper $\mathbb Z^2$-grading をもつものを正規拡大または八つの族へ分類する。いずれも大域次元は四だが、本稿の四生成元・二次・Hilbert 級数 $(1-t)^{-4}$ とは異なる解消型である。本稿の結論を記す際に Hilbert 級数の制限を省かない。[Rogalski–Zhang v2](https://arxiv.org/pdf/1101.1998v2)

Stephenson–Zhang, *Growth of graded noetherian rings*, pp. 1598–1601, (2-4) と Proposition 3.1(1),(4),(5) の掲載本文を確認した。連結次数付きで大域次元 $d$、右の AS-Gorenstein 条件を持つ場合、左右の自明加群の最小自由解消の各項は有限階数で、AS 指数 $e$ は $p_A(t)=H_A(t)^{-1}$ の次数に等しい。$e=d$ なら両解消は線形である。従って本稿の $p_A=(1-t)^4$ は $e=d=4$ および階数 $1,4,6,4,1$ を直接与える。この命題は Noether 性を仮定しない。[掲載本文 pp. 1599–1600](https://citeseerx.ist.psu.edu/document?doi=a397ab178a790c2f3b0071f5f79295cf9c661505&repid=rep1&type=pdf#page=7)・[掲載 DOI](https://doi.org/10.1090/S0002-9939-97-03752-0)

## ポテンシャル表示と全次数の正則性

| 一次資料・参照箇所 | 利用する内容と本稿との関係 |
|---|---|
| Dubois–Violette, *Multilinear forms and graded algebras*, Theorem 11、訂正を含む §9 | $N$次斉次・$N$-Koszul・有限大域次元・Gorenstein から preregular 多重線型形式による表示を得る。§9 は 3-regular form からの正則性の逆命題が成り立たないことを訂正する。形式の列挙を正則性の証明と同一視しない。[著者版 v4](https://arxiv.org/pdf/math/0604279v4)・[掲載版 DOI](https://doi.org/10.1016/j.jalgebra.2007.02.007) |
| Bocklandt–Schedler–Wemyss, Theorems 6.2, 6.8、Remark 6.3 | Koszul CY／$N$-Koszul twisted CY の記述には、potential 表示に加えて付随複体の正次数完全性と $H_0=A$ が含まれる。本稿の中心正則列・右イデアル等の証明がこの条件を支える。低次数の階数一致では代用しない。[原論文 v3](https://arxiv.org/pdf/0802.0162v3) |
| Lu–Palmieri–Wu–Zhang, *Koszul equivalences in A∞-algebras*, Corollary D、Definition 9.1、§9.3 | 連結次数付き代数の AS 正則性と実際の Yoneda 代数の Frobenius 性の同値。二次双対との同一視には、先に Koszul 性が必要である。本稿では成長条件も指定 Hilbert 級数から確認する。[掲載版](https://nyjm.albany.edu/j/2008/14-16.pdf) |

## ordinary twist による中山の正規化

Mori–Smith の仮定は $m$-Koszul AS 正則で、Noether 性を要求しない。本稿では $m=2$、大域次元・AS 指数とも四である。Theorems 3.2, 3.3 はトップ直線の安定化群を次数付き自己同型群と同定し、その作用倍率をホモロジー行列式とする。Theorem 4.4 は現行の符号付き巡回式、Corollary 4.9 は中山の中心性、Theorem 4.11 は $\operatorname{hdet}(\nu)=1$ を与える。§5.2 の右 twist $a*b=a g^{\deg a}(b)$ は現行規約と一致し、Theorem 5.5 により

$$
\nu_{A^g}=\operatorname{hdet}(g)^{-1}g^4\nu_A
$$

となる。実際のトップを固定する自己同型なら倍率は一である。これらは既知の構造結果であり、単冪解除・その標準性・中央化群への本稿の適用と区別する。[Mori–Smith 原論文](https://arxiv.org/pdf/1502.06015v1)

Mori–Smith の訂正（J. Algebra 493 (2018), 500–501）は刊行版 §2.2 のホモロジー行列式の定義を対象とし、その性質に関する主張は正しいと出版社掲載の著者要旨が明記する。訂正本文は403で未照合のため、訂正後の Ext 作用による定義式自体は採録しない。現行のトップ直線上の倍率という規約は、直接読んだ Theorem 3.3 に依拠できる。[出版社の訂正要旨](https://www.sciencedirect.com/author/22235786300/s-paul-smith)・[訂正論文 DOI](https://doi.org/10.1016/j.jalgebra.2017.08.027)

**有限位数への ordinary twist による帰着という存在結果は先行する。** Reyes–Rogalski–Zhang, *Skew Calabi–Yau algebras and homological identities*, Theorem 7.8 は、標数零の代数閉体上、noetherian な連結次数付き AS-Gorenstein 代数、非零 AS 指数、$\operatorname{hdet}(\nu)=1$ を仮定し、一つの次数付き自己同型で twist して中山を有限位数にできることを示す。Lemmas 7.6–7.7 とその証明は自己同型群の中心と単位元成分の冪写像を用いる。Corollary 0.7 はその skew CY への適用である。この結果は一様な数値上限や終端係数族の全リストを与えない。本稿では、四生成元を保って $\nu_C^4$ がスカラー、$\nu_C^{16}=1$ となる七型・38参照へ具体化し、全許容係数での正則性と全表示間の同型を与える点を比較する。有限位数化自体を新規な主張とせず、Noether 仮定の除去だけの優先権も主張しない。[RRZ Theorem 7.8](https://arxiv.org/pdf/1302.0437v2)

RRZ の Definition 1.1／Lemma 1.2 における連結次数付き ASregular と skew CY の同値には Noether 仮定はない。一方、同論文の twist 公式 Theorems 0.3／5.4 は Noether 仮定と左 twist の規約を持つため、現行の右 twist への適用には Mori–Smith Theorem 5.5 を直接用いる。RRZ Lemma 6.2／Proposition 7.5 のスカラー化・CY化には変数追加や多重次数 twist を用いる場合もあり、同じ四生成元を保つ本稿の帰着とは対象が異なる。[RRZ 本文](https://arxiv.org/pdf/1302.0437v2)

Ingalls v1 Theorem 13.1.1は、Koszul AS正則・大域次元 $d$ の範囲でNoether仮定なしに、位数の素因数を $d$ の素因数に限る一自己同型twistを与える。四次元なら有限2冪位数となるが、一様な射影位数四や全係数終端表はこの定理だけの結論ではない。Proposition 3.2.1の単冪解除も先行結果として併記する。従ってRRZとの比較だけで「Noether仮定を除いた有限位数化」を本研究の追加成果とする記述は用いない。

## Calabi–Yau 基底と一般 twisting system の区別

Dubois–Violette §7 の Propositions 12–13 と式 (51)–(55) は右 ordinary twist と可換な twist の合成を扱う。式 (55) 直後には、形式を保つ群に適切な冪根があれば巡回性を回復できること、その群が小さいため冪根が存在しない場合もあることが明記されている。従って「安定化群内の冪根による CY 化」と「その障害」という機構も既知である。[著者版 §7](https://arxiv.org/pdf/math/0604279v4)

三次元では、この差が完全な分類結果として現れる。いずれも基礎体は標数零の代数閉体である。

| 一次資料・参照箇所 | 結論と本稿で区別すべき範囲 |
|---|---|
| Itaba–Matsuno, *AS-regularity of geometric algebras of plane cubic curves*, Theorems 1.1／4.4、Corollary 3.7 | 全三次元二次 AS 正則代数は CY AS 正則代数と次数付き Morita 同値。non-EC では単一の次数付き自己同型 twist を与える。[著者版 v3](https://arxiv.org/pdf/1905.02502v3)・[J. Aust. Math. Soc. 112 (2022), 193–217](https://doi.org/10.1017/S1446788721000070) |
| Matsuno, *A complete classification of 3-dimensional quadratic AS-regular algebras of Type EC*, Proposition 3.11、Theorem 4.8、Remark 4.9 | CY の単一自己同型 twist として得られるのは Type E 以外であり、Type E は同型を除きちょうど二つ。二例外も一般 twisting system では CY から得られる。[著者版 v2](https://arxiv.org/pdf/1912.05167v2)・[Canad. Math. Bull. 64 (2021), 123–141](https://doi.org/10.4153/S0008439520000302) |

Zhang, *Twisted graded algebras and equivalences of graded categories* は一般 twisting system と次数付き加群圏の同値の基礎文献である。ミシガン大学所蔵の[掲載版全文](https://hdl.handle.net/2027.42/135651)で Theorem 1.1 (p. 281), Theorem 3.5 (p. 294), Theorem 5.11 (p. 308), Proposition 5.13 (pp. 309–310) を照合した。Proposition 5.13 は標準次数の可換多項式環の全 twisting system による twist を射影線型群の共役類で分類する。本稿の ordinary twist に必要な正則性保存・中山公式は直接読んだ Mori–Smith Theorem 5.5 に依拠できる。[Zhang 掲載版 DOI](https://doi.org/10.1112/plms/s3-72.2.281)

本稿は基底を CY に限らず、具体的な有限終端族から単一 ordinary twist で全対象を表示する。三次元の二例外から四次元の例外を推論せず、現行四次元の CY 化の障害には原稿内の個別証明を用いる。

### 一般Hopf cocycleとquantum-symmetric同値

Huang–Nguyen–Ure–Vashaw–Veerapen–Wang, *Twisting Manin's universal quantum groups and comodule algebras*, Adv. Math. **445** (2024), 109651, [DOI 10.1016/j.aim.2024.109651](https://doi.org/10.1016/j.aim.2024.109651)、[arXiv:2209.11621v3](https://arxiv.org/html/2209.11621v3)のTheorem H（Theorems 4.2.1, 5.1.1）が基本的な先行結果である。任意のHopf coactionのcocycle twistは $N$-Koszul AS正則性と大域次元を保存する。代数閉体上では同大域次元のKoszul AS正則代数が一つのquantum-symmetric同値類をなし、その中で同Hilbert級数とHopf cocycle twist同値が同値になる。本文pp.3–4, 23, 30–32を照合し、Hopf代数の有限次元性・対象のNoether性を追加しない。Theorem Cは任意Hopf cocycleのManin普遍量子群での実現、Theorem Dは一自己同型Zhang twistの実現である。著者はCharlotte Ureを含む六名である。

Huang–Nguyen–Vashaw–Veerapen–Wang, *Quantum-symmetric equivalence is a graded Morita invariant*, Proc. Amer. Math. Soc. **153** (2025), no.4, 1389–1409, [DOI 10.1090/proc/17113](https://doi.org/10.1090/proc/17113)、[arXiv:2405.12201v2](https://arxiv.org/html/2405.12201v2)のTheorem 1.4は、$m$次斉次代数の次数付きMorita同値からquantum-symmetric同値を導く。一般Zhang twisting systemによるtwistもManin普遍量子群のHopf $2$-cocycleとして実現する。

同五著者の *Quantum-symmetric equivalence for superpotential algebras*, Int. Math. Res. Not. **2026**, no.17, rnag184, [DOI 10.1093/imrn/rnag184](https://doi.org/10.1093/imrn/rnag184)、[arXiv:2507.05612v2](https://arxiv.org/html/2507.05612v2)のTheorem 3.3.6は、この2024年定理の代数閉体仮定を除く拡張であることを直前で明記する。Corollary 3.3.10は $H=(1-t)^{-m}$ の同型類を多項式環のManin普遍量子群のleft cleft Galois object、次元を保つfiber functorで記述する。AS正則性の定義には有限GK次元を含めないが、本稿の指定Hilbert級数の対象にも適用される。§4の四生成元の例は大域次元三である。基本的な同値類の結論を2026年の初出とはしない。

従って本研究の全対象は、**一般Hopf cocycle twistでは多項式環と同じ一類**になる。これは上記定理の本研究への適用であり、一自己同型によるordinary Zhang twist、一意な終端、通常の $\mathrm{GL}_4$ 同型類、関係閉包の成分を同一視する結論ではない。この広い同値関係を無視して「twistを除いて分類」とだけ述べない。

## 関係空間による同型判定の範囲

二次表示 $T(V)/(R)$ の次数付き同型は、線型同型が関係空間を移すことと同値である。本稿はこの基本原理を終端表示から復元した最終六平面に用いる。Bell–Zhang, *An isomorphism lemma for graded rings*, Theorem 0.1 は、任意の基礎体上の連結次数付き・次数一有限生成代数間で、通常の代数同型が存在すれば次数付き同型も存在することを示す。Noether 性・domain 性は不要である。したがって本稿の同型類は次数を忘れた $k$ 代数の同型類にも対応するが、任意の同型が次数を保つことや、非次数付き自己同型群の全記述は結論しない。[Bell–Zhang 原論文](https://arxiv.org/pdf/1509.08812v1)

原始四乗根の符号を替える係数共役は両一覧の方程式・階数条件・軌道を対応させても、$k$ 線型同型とは限らない。通常の $k$ 代数同型があれば Bell–Zhang により次数付き $k$ 同型が存在し、中山のスカラーを保つため、反対符号の代表は非同型である。固定した符号の二進族における $t\leftrightarrow-t$、二重根主曲線における $z\leftrightarrow-z$ の基底変換は $k$ 線型であり、別に同定できる。各代表の次数付き自己同型群は関係空間の安定化群から求める。

## モジュライと既知族の比較

### 個別成分の認定と既知の変形計算（2026-12-03）

[独立モジュライ稿](../../papers/as4-moduli.tex)は、全AS4を含む次数3の決定式スキームX3と、独立に全域正則性を持つ滑らかな係数族、接空間と非零二次障害を使い、277成分の個別次元を認定し、W₀を含む成分が一意かつ21次元であることを示す。関係空間次元の確定分布は24:2、23:2、22:1、21:2、20:1、19:7、18:18、17:27、16:69、15:148であり、全表と証明書の所在は[現行モジュライノート](../MODULI.md)に置く。通常Clifford、対称中心拡大、微分Ore、量子、通常Sklyanin、$S_\infty$、Q、Vについては、BILN §3.1 Proposition3.8とTables1–2に対応するHH²₀・KS階数が既にあり、Type Hの剛性もTable3に記録されている。既知族やその変形次元自体の新発見を主張しない。全成分の網羅性、二つの例外Sklyanin剛性成分や有限終端の追加成分と全既知族との同定、独立した新規性・優先権は未確認である。Q,VのTable1の評価点は1/7と31/49で、独立QQ計算は双方h=2を使う。BILNのGAPコード自体は再実行していない。

通常Sklyaninの六関係と許容域はBILN Table7およびSmith–Stafford p.260式(0.2.2)・Theorem0.3を照合した。α=2,β=3,γ=−5/7でΘrank43・軌道15・合成17を独立計算し、γの二偏微分も含めた。BILN Table2の別行「Sklyanin twist」はKlein四群のcocycle twistであり、単一自己同型による通常twistとは区別する。通常CliffordはBILN Table8の24係数族に対応し、24係数はGr(6,Sym²V)のアフィンチャートそのもの。CV Theorem1.1と§1.1・§1.3、2014訂正Remark3の後およびRemark8を今回も一次全文で確認した。可換双対では新旧の基点なしが一致する。四周期qᵢ=zᵢ²−cᵢzᵢ₊₁zᵢ₊₂, c=(2,3,5,7)の明示点は手計算で基点なし、Θrank36・軌道15・係数微分24であり、可換次数5の全射性も独立に検算した。既知のKS数値を独立計算の代用にしていない。

$S_\infty$はBILN Tables2,8の既知族であり、通常Sklyaninの射影位数四の自己同型による通常twistと具体的に同定する。表示はAndrew Phillip Davies, *Cocycle twists of algebras*（Manchester博士論文、2014、[arXiv:1502.06101v1](https://arxiv.org/pdf/1502.06101)）p.140式(6.1.3)と照合した。同論文p.90 Lemma4.1.3・式(4.1.4)はKlein四群のcocycle twistの六関係であり、この二種類のtwistを区別する。Smith–Stafford Propositions2.4–2.5（掲載pp.267–268）の楕円四次曲線と四つの孤立座標点の記述は、指定開域で自己同型を単項行列へ絞る入力である。[Smith–Stafford掲載版](https://www.numdam.org/article/CM_1992__83_3_259_0.pdf)

通常Sklyaninと$S_\infty$の二つの17次元成分の相違は、関係空間と対称二次テンソル空間の交叉次元を使って証明する。標準Sklyaninパラメータの開域における相対自己同型空間の七支配枝の像はこの二つにまとまり、例外64枝の像は二軌道にまとまる。後二軌道はそれぞれ15次元の剛性成分を与え、六つの単項置換候補に対する厳密な階数条件によって互いに非同型である。一般自己同型群次元は1、同型商次元は0、GL4商スタック次元は−1である。この相対自己同型空間の記述を、全退化Sklyanin表示や他の全終端の処理と同一視しない。全域同定・枝分解・二剛性成分の独立した新規性と優先権は未確認である。

BILN Tables1–3においてHH²₀が零と記録されている行は、Table3（掲載p.19）のCentral Ext. Type Hであり、Para0、$(\dim HH^1_0,\dim HH^2_0,\dim HH^3_0)=(1,0,2)$である。Table11（掲載p.31）の六関係は、$x_1^2-x_2^2+x_1z$、$x_1x_2-x_2x_1+i x_3^2$、$x_2x_3-i x_3x_2$、$[z,x_j]$である。Le Bruyn–Smith–Van den Bergh掲載版Theorem3.2.6（pp.185–187）のType Hは、$\alpha=0$、$l_1=x_1$、$l_2=l_3=0$のこの正則中央拡大を明示する。連続パラメータや追加の非退化条件はない。Theorems3.1.3／2.6とCorollary2.7により、Koszul性、AS正則性、Hilbert級数$(1-t)^{-4}$、$z$の正則性が得られる。[独立検査](../../code/verify_moduli_rigid_h.py)は$\mathbb Q(i)$上で$\mu,\Theta,O$の階数44,45,15、非零最大小行列式$i,-2^{23}i,-2^5i$を計算し、15次元剛性成分を認定する。一次中心条件行列の階数は3で$Z(H)_1=kz$である。一方、二つの例外Sklyanin通常twistでは、$\mathbb Q(t)$、$t^2=-3$上の40×4の一次中心条件行列の階数が4であり、一次中心は零である。従ってこの既知H行との非同型は確定する。Hの一般自己同型群次元は1、同型商次元0、GL4商スタック次元−1で、Q,Vの一般自己同型群次元2とも区別される。表の他行の全特殊値や他の既知double Ore族との同型を全て除いたという主張ではない。[Type Hの一次出典](https://sites.math.washington.edu/~smith/Research/Central-extns.pdf)

同じ表でQ,Vを成分候補とすることと、二つの閉包が異なると証明することは別である。現行S稿の積を含む中山スペクトル不変量により一般点が非同型であり、今回の成分認定と稠密可構成像の交差を組み合わせて、二つの15次元成分を分離する。これで BI Question 6.2 の一般係数での非同型性が従う。全既知族との新規性比較は未完である。

有限終端FB1のε=1の16点とPH1の8点は、元の全許容条件を保持し、全ての根でμrank44・Θrank45・軌道rank15を確認している。[有限終端検査](../../code/verify_moduli_finite.py)は四次トップを六関係から再構成し、真の中山をそれぞれ `diag(α,α,β,−α)` と `diag(1,1,1,−1)` と求める。全非同型と全Autには、固有空間内の正規直線と関係係数の直接比較を用いる。Type HはFB(1,−i,i,1)で、基底変換 `(a,b,c,d)=(iz/2,x₁+z/2,ix₃,ix₂)` により六関係が一致するため、別の追加成分には数えない。Clifford–Oreの八つの15次元成分を合わせた追加は31個である。後者の真の中山の行列式は±i、Q/Vは全係数で−1であり、同じ一般Aut次元2でも既存Q/Vとは異なる。例外Sklyanin二軌道では中山のスカラー因子も復元し、行列式が原始三乗根となることを使う。これらの認定を、全既知族との新規性比較の完了とはしない。

FB1・OS1・RO3の全通常twist像は、FBの16剛性成分とClifford–Oreの8成分の和と決定した。PHの指定した四つの奇数枝には、右twist後の全関係が対称になる明示表示があり、通常Clifford成分に含まれる。PH全twist部分像は16個の15次元軌道閉包と決定し、奇数別一軌道を負恒等一交換子24成分へ含めた。PH奇数側は六軌道を次元確定済み成分へ含め、最後の二軌道を同じ20次元既約像W₀へ含めた。W₀は有理20次元で、それを含む成分は一意かつ21次元である。これらは分類本体の個別終端の全域AS十分性と六関係から得た結果であり、外部文献の未確認な同型判定を代用していない。

量子多項式の全通常twist像は、全係数と特殊係数で増える全Autを含めて、18次元一つ・16次元五つの正確に六成分へ分解する。ただし三巡回像Y₃は巡回Sklyanin–Ore17成分、四巡回像Y₄は$S_\infty$17成分へ真に含まれ、全AS側の追加成分に数えない。互換像Tと二重互換二像は、全AS側でも相異なる16次元成分である。さらに巡回OreとスカラーOreが別々の17次元成分を与える。両者の一般第一点集合は平面上の滑らかな三次曲線と平面外の孤立点からなり、この内在的分解とOre生成元の作用行列λK・λIの非共役性が分離を与える。

上記TはBILN Table11のOre Ext. Type $S_2$の$p_{\mathrm{lit}}=-1$の枝である。`(y₁,y₂,y₃,t)=(i(x₀−x₁),x₀+x₁,x₂,x₃)` と取ると、同表の係数は `(α,a,d)=(A,−C/B,C⁻¹)` になる。巡回Oreは同表のType $A_2$、スカラーOreはType $A_1$で、いずれも$c=1$、$p_{\mathrm{lit}}=1$、`(a,b,d)=(p,q,λ)` である。全係数の六関係一致は[量子twist検査](../../code/verify_moduli_quantum_twists.py)と[スカラーOre検査](../../code/verify_moduli_scalar_sklyanin_ore.py)に収録する。Type A₂のTable3の $(\dim HH^1_0,\dim HH^2_0,\operatorname{rank}KS)=(2,3,3)$ とも整合する。これらは既知族の独立な成分認定・包含・相違の証明であり、代数族そのものの新発見ではない。二重互換二族と全既知族との厳密な対応は未完である。[BILN一次全文](https://arxiv.org/html/2511.08390v1)

正三重固有値層のCH二成分・CN一成分、負三重層のQH1・QH2・QH4二根・QH5四根から、さらに11成分を認定する。次元は正側18,18,17、負側19,18と16が六つである。全根の厳密計算は[三重固有値検査](../../code/verify_moduli_hyperplanes.py)、全許容係数での正則性と必要な同型判定は分類本体のdirect334・335・336・337を入力とする。真の中山、一般Aut次元、一般一次中心を使って認定済みの他成分と分離するが、先行文献の全行への同定と独立した新規性は未確認である。

量子自己同型の既知結果はHai Jin, *Graded automorphisms of quantum affine spaces*, [arXiv:2502.09946v1](https://arxiv.org/html/2502.09946v1), IntroductionとTheorem4.5を確認した。qᵢⱼ≠1の場合のトーラスとcompatible permutationsは既知の部分であり、新稿の正規一次元による短い証明を新しい群分類とはしない。基底規約が逆向きの出典ではqとq⁻¹を対応させる。

[Stacks Tag054K](https://stacks.math.columbia.edu/tag/054K)のChevalley定理、[Tag0AFR](https://stacks.math.columbia.edu/tag/0AFR)の商スタック次元公式を確認した。GL4商は関係空間次元から16を引くためQ,Vでは−1となる。一般同型商の次元1と矛盾しない。Rosenlicht原著の一次全文は今回取得できず、一般有理商の存在は既知定理として参照する。有理商の次元と有理多様体であることは別である。個別成分の認定はその定理に依存しない。

### 半単純二対二・一交換子終端と特殊twist

現行稿の `sec:moduli-sem22` は、既存全係数表と通常twistを入力に、通常像Z22の18次元成分、例外トーラスの15次元成分、境界の16次元CY成分を認定する。第一源10・第二源8の全相対Aut分解と全twist像次元18、境界の割線成分への全域包含も証明する。残余17次元像W_aは一意な19次元Z_axに余次元2で入る。さらに中心二元核第二型の17次元Z_cbを非零二次障害で認定し、零交換子・半単純(2,2)全通常像閉包=Z_ax∪Z∞∪Z_cb、次元19・17・17を得る。認定総数と下界は88だが、これらの全公表族との同定・初出性は未確認である。

[BILN v1](https://arxiv.org/html/2511.08390v1)のTables 1–2・8でSklyanin変形S_{d,i}等の表示と変形次元を再確認した。S_{d,i}のHH²₀/KS階数3という数値だけでは、Z22との同型や同じ関係成分を意味しない。[Davies学位論文](https://pure.manchester.ac.uk/ws/files/54553770/FULL_TEXT.PDF)の印刷頁141–142、式(6.1.3)–(6.1.4)、Theorem 6.1.10も比較対象とした。今回の三表示について全既知族との明示同型を確定したとは扱わない。BILNのプログラムは再実行していない。

残余17次元像と既知S∞の比較では、真の中山−I、非零反転奇作用素の半単純(2,2)型、純対称関係次元2が共通なので、これらから非同型を推論できない。残余像は非零rank2対称関係を全域で持ち、S∞の一般対称鉛筆は四つの相異なる特異比を持つ。この閉incidence条件と同じ像次元17から、両像閉包を区別する。成分の区別は原稿内の証明であり、残余像の包含先は一意な19次元Z_axと確定した。全公表族との同定と先行研究上の初出性は未確認である。

### 中心二元核第二型と既知double extension O（2026-12-03）

[BILN v1 Table 6](https://arxiv.org/html/2511.08390v1)のOの六関係を一次本文で確認した。中心二元核第二型のf=g=0切片は、(w,x,y,z)=(c,iλd/r,a,ib)、h_lit=λ、f_lit=r²/λ²でその部分族へ全係数同定される。r²−λ²=1なのでf_lit−1=λ⁻²≠0、h_lit²(f_lit−1)=1である。一般f,gでは、Oの関係zy+yzにifw²−ig f_lit x²が加わり、他の関係は同じ表示となる。96係数の一致と六列変換det=−(λ/r)³は `code/verify_moduli_central_binary_component.py` の `literature_comparison` で厳密再現する。これは文献表からの明示比較であり、AS十分性の追加入力ではない。

付加項零の既知O族は二組の生成元の独立伸縮を持つのでAut次元≥2であり、一般Aut次元1のZ_cb全体と同一ではない。二つの平方項を許した全族の別の既知表示、17次元成分認定、非零二次障害の初出性は未確認である。既知切片を含むことと全族の新規性を区別する。

### 半単純零交換子の21次元成分と三元核

曲率恒等式と16次元Schur源、PHへの多項式曲線、W₀の有理性は独立稿で直接証明する。新しい成分Yの認定はPH接空間21と三元核の有限AS判定を使い、四次元全atlasの網羅性を入力しない。Iyudu–Shkarin出版版 *Potential algebras with few generators*（Glasgow Math. J. 62 (2020), S28–S76）のTheorems 1.7–1.8、P1–P14、T1–T21、Lemma 6.1を一次本文で確認した。左右三収縮全階数の三次ねじれポテンシャルが対象で、正則行の四次元数15と非正則行の17・21・24を区別する。arXiv v1のTheorems 1.6–1.7とは番号が異なる。二次双対E3=4・E5=0から元の四元代数のAS性へ戻す部分は、[三元核の現行証明](../proofs/SCALAR_MINUS_ZERO_RANK_THREE_SEMISIMPLE_TERNARY_CORE.tex)の有限十分性を使う。[出版版一次本文](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CBB38AE7F7A44C9E596680820EF3B8D3/S0017089520000233a.pdf/potential_algebras_with_few_generators.pdf)

BILNの既知族一覧との全表示同定、曲率恒等式の古典的不変式論との関係、Yの族そのものの初出性は未確認であり、新規性・優先権を確定していない。W₀の有理性をYやその同型商の有理性へ拡張しない。

現行稿は特異Gram層の中心商Hilbert列(1,3,2)を用い、rankC=1の全有限実二次双対像⊂T2とそのAS像閉包=T2、rankC=2の全有限実二次双対像⊂Yを直接証明する。特異K・D階数四を平方関係障害と全係数対合変形で処理し、非零反転奇作用素が半単純(1,3)型でc(R)=0となる限定層の全AS関係像の被約閉包が、正確にY∪Z_zb（21次元・19次元の二成分）となることを示す。実二次双対有限な全候補の同じ包含も証明する。証明は `cor:moduli-rank-one-full-in-t2`、`cor:moduli-rank-two-full-in-y`、`thm:moduli-semisimple-layer-exhaustion`。これは既認定成分に対する限定層全体の網羅性の内的証明であり、既知族の初出性や新しい成分の追加を主張しない。

BILN v1 §2.3で補助FrobeniusモジュライとKoszul条件を分ける設定を確認したことを入力範囲とし、本稿でもアポーラ14641、実二次双対の有限性、AS正則性を区別する。今回の全層包含を既存のFrobenius族の表や低次数接空間だけから導いたとは扱わない。この限定層の網羅定理と先行文献との網羅的照合、曲率・変形法の新規性、優先権の確認は未完である。

### Ore拡大・中央拡大の全係数での正則性

- Liu–Wang–Wu, *Twisted Calabi–Yau property of Ore extensions*, J. Noncommut. Geom. 8 (2014), 587–609, DOI [10.4171/JNCG/165](https://doi.org/10.4171/JNCG/165) の掲載版Theorem3.3（p.602）とLemma1.3（p.590）を確認した。前者はtwisted CY基礎代数の任意の自己同型と斜導分によるOre拡大が、次元を一つ増したtwisted CY代数になることを示す。後者はaugmentationを持つtwisted CY代数のAS正則性を与える。本稿では基礎を$k[a,b,c]$、自己同型を恒等とし、任意の斉次二次導分$\delta$の18係数全体へ適用する。PBW基底からHilbert級数$(1-t)^{-4}$と有限増大を別に確かめ、二次PBWのKoszul性には既に照合したPriddy Theorem5.3を使う。低次数の階数だけで正則性を結論しない。[掲載版全文](https://ems.press/content/serial-article-files/30578?nt=1)

- 正則単冪第二行の一般 CY 軌道は Pym §3.6 の E(3)、逆 twist 閉包は Lecoutre–Sierra の既知族 R(3,s) に一致する。BILN Table 8 の六関係を全 s で比較した。正則単冪層内での他三行との相異性、PBW 全域、および関係空間での接次元15は独立稿に示す。[原著](https://doi.org/10.1017/nmj.2017.29)・[通常像の同定](../proofs/MODULI_REGULAR_UNIPOTENT_CY.tex)
- Pym §3.5、式(10)–(11)は、可換三変数の発散零二次導分によるOre拡大を扱う。三つの非共線な射影特異点の選択と非零係数の正規化を使う六係数表示は一般部分の正規形であり、全発散零導分の被覆とはしない。BILN Remark5.13の$S(2,3)^\sigma$は、三変数を同じスカラー倍にし、Ore変数へ三変数の一次結合を加える自己同型の通常twistである。共通スカラーは関係平面を変えず、twistにより導分へ一次式とEuler導分の積を加えられる。任意の二次導分は$\delta=\delta_0+\frac14(\operatorname{div}\delta)E$、$\operatorname{div}\delta_0=0$と分解する。この構成の対応と、特異な係数上で増える全自己同型によるtwistの被覆は別に証明する。BILN Table2のこの行はPara10、$(\dim HH^1_0,\dim HH^2_0,\operatorname{rank}KS)=(4,9,9)$であり、本稿の18係数Ore族の21次元成分と整合する。[Pym一次全文](https://arxiv.org/html/1403.6444v1)・[BILN一次全文](https://arxiv.org/html/2511.08390v1)

- Le Bruyn–Smith–Van den Bergh, *Central extensions of three dimensional Artin–Schelter regular algebras*, Math. Z. 222 (1996), 171–212, DOI [10.1007/PL00004532](https://doi.org/10.1007/PL00004532) のTheorem3.1.3・式(3.2)（p.181）、Theorem3.2.6のType Aの計算（pp.185–186）を掲載版で確認した。商関係が$f_i=x_i^2+p x_jx_k+q x_kx_j$なら$\sum_i x_if_i=\sum_i f_ix_i$で$Q=I$となる。$l_i=\sum_jL_{ij}x_j$、$L=L^{\mathsf t}$なら、式(3.2)はその補助係数を零にして満たされ、$t_i z^2$の三係数も任意でよい。したがって商がAS正則であれば、対称$L$の六係数と$t$の三係数の全域で四次元AS正則性が従う。Theorem3.2.6のgenericという表現だけに依存せず、一般定理3.1.3を直接適用する。Koszul性・中心元の正則性・Hilbert級数にはTheorem2.6とCorollary2.7も用いる。[著者公開の掲載版](https://sites.math.washington.edu/~smith/Research/Central-extns.pdf)

- 上の商の入力はIyudu–Shkarin, *Three dimensional Sklyanin algebras and Gröbner bases*, J. Algebra 470 (2017), 379–419, [arXiv:1601.00564v2](https://arxiv.org/html/1601.00564v2)（2016-08-27）Theorem1.1とCorollary6.1の本文で確認した。少なくとも二つの係数が非零で$p^3=q^3=r^3$が成り立たなければ、$Q^{p,q,r}$はKoszulで多項式型Hilbert級数を持ち、三次元CYである。本稿の$r=1$、$pq\ne0$、$(1+p^3+q^3)^3-27p^3q^3\ne0$という開域はこの条件を満たす。元のATV1990全文を未取得のまま定理番号を推測して引用する必要はない。

BILN Table2のCentral Extensions行はPara11、$(\dim HH^1_0,\dim HH^2_0,\operatorname{rank}KS)=(1,7,7)$であり、本稿の22次元成分・一般同型商次元7と対応する。同表のCentral Extensions twistは五係数族で、Remark5.13は$L=0$の中央拡大を$\operatorname{diag}(1,1,1,-1)$でtwistすると定める。Table2の数値は$(1,4,4)$で、Theorem5.11・Table4は既にこの族の成分認定を述べている。現行稿ではTable7の六関係との全係数対応を与え、その飽和像閉包が正確にZ_zbであると示した。QH1は中山が$-I_3\oplus1$、Z_zbは$-I$なので異なる。代数族や成分性そのものの新規性は主張せず、独立再認定・有理性・全係数源と境界包含を区別する。

### 零水平ブロック成分と既知中央拡大

LBSV掲載版のTheorem2.6(5)、Corollary2.7、Theorem3.1.6（線形項零、Q=I）を2026-12-03に再確認した。現行稿のZ_zbは `{v,x_i}=0, ∂_i f+g_i v²=0` であり、vの符号を変える自己同型による右twistを戻すと `[v,x_i]=0, ∂_i f−g_i v²=0` となる。従って既知の中央拡大構成の範囲にある。正規拡大の三次交差条件は本文の式(ZB5)で全係数に対して直接確認し、全次数正則性を有限アポーラ階数から推測しない。[著者公開掲載版](https://sites.math.washington.edu/~smith/Research/Central-extns.pdf)

BILNの一次確認箇所はRemark5.13（PDF掲載p.24）、Table7（p.27）、Table2（p.18）、Theorem5.11・Table4（pp.23–24）。生成元をv=X3、(u0,u1,u2)=(X1,X2,X4)とする。Hesse切片F_iii=c,F_012=dでt=d−λ≠0なら、文献係数はq=(d+λ)/t、b=c/t、(c0,c1,c2)=(g2,g0,g1)/t。逆はc=b、d=(q+1)/2、λ=(q−1)/2、g=(c1,c2,c0)。六関係の全係数一致を検算した。Hesse飽和の稠密性と文献関係の全域独立性により閉包は一致するが、全Mの点ごとの五係数表示は主張しない。尖点三次3x0²x2+x1³を持つMのAS点は、Jordan平面の明示的Ore拡大によりこの区別を示す。証明の正本は `prop:moduli-zero-bracket-biln`。[BILN v1一次本文](https://arxiv.org/html/2511.08390v1)

三元核にはIyudu–Shkarin出版版Theorem1.7のP1–P14を用い、左右縮約rank3、B3=10、B4=15という仮定を保持する。基準点はP1(a,b)=(1,0)で、六関係のQQ接空間計算から関係成分19・一般Aut1・同型商4を独立に得る。内在的分解の復元による関係成分の有理性と、全D可逆Schur源の境界包含は現行稿内の証明である。これらの結論の独立した新規性・優先権は未確認である。

### 特異Gram境界の族と非Koszul点

三平方・二平方横断の全係数AS性と全同型には、現行分類の `SCALAR_MINUS_ZERO_RANK_THREE_THREE_SQUARES.tex` の `thm:scalar-minus-ternary-three-squares`、`SCALAR_MINUS_ZERO_RANK_THREE_TWO_SQUARE_TRANSVERSE.tex` の `thm:minus-two-square-transverse` を用いる。モジュライ稿の追加結果は飽和像T3⊊T2⊊Yの18/19/21次元、全係数Gram階数、既認定成分への全像包含であり、族自体の初出性を主張しない。

階数5点の実商の基底には G. M. Bergman, *The diamond lemma for ring theory*, Adv. Math. **29** (1978), 178–218, [DOI](https://doi.org/10.1016/0001-8708(78)90010-5), **Theorem1.2（pp.181–182）**を使う。[掲載版](https://jthartwig.net/F20-699/papers/Bergman-1978.pdf)と[著者訂正表](https://math.berkeley.edu/~gbergman/papers/updates/diamond.html)を2026-12-03に確認した。適用条件は次数辞書順の下降鎖条件、全六簡約の順序適合、全17重なりの解消、包含曖昧性なし。自由二生成部分代数・指数増大・実14641双対の非Koszul性・Yへの明示退化は本稿の具体的証明である。BILNの補助FrobeniusスタックがKoszul条件を課さないという対象の区別は保持する。既存の独立非Koszul稿を置換せず、ここでは同じY上でのAS点と非AS点の配置を扱う。非Koszul例一般と今回の境界配置の優先権は未確認である。

### 曲率スカラーとAronhold不変量

Dolgachev, *Classical Algebraic Geometry: a Modern View* の[公開稿](https://mathweb.ucsd.edu/~eizadi/207A-14/CAG.pdf)を2026-12-03に確認した。確認版は722頁の公開稿であり、2012年Cambridge刊本のページ付けとは区別する。公開稿§3.1.2の式(3.7)はf_a=Σx_i³+6a x0x1x2、式(3.9)はAronhold四次不変量S(f_a)=a−a⁴（公開稿本文pp.131,133）。§3.4.3にもS,Tの不変式論を記す。従って本稿F_iii=c,F_012=dではS(F(x,x,x))=c³d−d⁴であり、γ(F)=−S(F(x,x,x))。同じGL3重みdet⁴とHesse飽和の稠密性により全Fへ拡張できる。γを新しいスカラー不変量と呼ばない。C_F²=γIという作用素恒等式の先行研究上の位置は別に未確認である。

### 特異Gram境界のFrobenius性とKoszul性

Bhatoy–Ingalls–LaRoche–Nookala, arXiv:2511.08390v1, Introduction、§2.3 と Remark 2.11 は、Hilbert級数(1+t)^4の次数付きFrobenius代数のモジュライを定義し、Koszul条件を別に扱う。2026-12-03に一次HTML本文を確認した。Question 2.12は同Hilbert級数の非Koszul Frobenius代数の存在を問い、Question 2.13は有限個の代数条件によるKoszul判定を問う。[v1 §2.3](https://arxiv.org/html/2511.08390v1#S2.SS3)

本稿 `prop:moduli-singular-rank-five-nonkoszul` の実二次双対EはHilbert列14641の有限Frobenius代数だが、A=E!の次数5が59次元となるのでEもAも非Koszulである。`prop:moduli-singular-rank-three-as` は別の点について12右イデアルの全コロンとTorの二重帰納からKoszul AS4を証明する。有限双対・接空間の一致だけで正則性を判定せず、この二例を区別する。両点は同じ21次元成分Y上のX3正則点である。

本研究の既存独立稿 [nonkoszul_frobenius_ja.tex](../../papers/nonkoszul_frobenius_ja.tex)、第1.0版（2026-11-07）は、標数が2でない体上のgraded symmetricな肯定例と整数バー証明書を既に与える。その通常の中山作用は一次部分で−Iである。今回の階数5例は通常の対称Frobeniusで中山作用Iとなり、標数零で既存例と次数付き非同型である。従って系 cor:moduli-symmetric-nonkoszul は「別の肯定例」として扱い、存在質問を今回初めて解いたとはしない。今回の追加の意義は、Y内のX3正則点にある非Koszul境界を明示したことである。旧独立稿の定理・trace対合を読み比較したが、全書換え・バー証明書は今回再検証していない。外部の独立した先行解答の有無の網羅的調査は未完である。

内在的認識は非零の反転奇作用素が(1,3)半単純でc(R)=0となる層に限る。F=g=0の全AS関係像の閉包は、既存三平方族の18次元像T3に一致すると証明した。対角源から三平方表示への六関係変換を明示し、d_*=-1を実二次双対の無限性で排除する。点ごとの通常表示の分類とは区別する。これらの新規性・既知表示との全同型比較は未確認であり、先行研究の一般定理から無条件に導いたとはしない。

### 終端係数の正規化による像次元上界

本稿の像次元補題は、終端係数域$S$の相対自己同型スキーム$P$の**全既約成分**$F$について、$S'=\overline{\pi(F)}$とすると通常twistの飽和像が$\dim Z\le15+\dim S'$を満たすことを示す。自己同型群の単位成分とスカラーによる自由な$(\dim\operatorname{Aut}+1)$次元のファイバーを使うため、自己同型群が跳ぶ係数上の垂直成分も対象に含まれる。一般自己同型群だけを数えて未知の枝を除く方法ではない。

発散零二次導分の全15係数族は、$\det(v,q(v),Dq_vq(v))$の非零・恒等零の場合に分け、九係数族と六係数族で次数付き同型まで被覆する。後者では射影平面の一般の葉の接線が一つの点を通る直線束になることを代数的に証明する。この全域被覆からCYの$\beta$型と可換三変数Oreに帰着する$c\ge4$終端の全通常twist像は次元24以下となる。Pymの一般六係数正規形を特殊点へ無条件に延長して得た結論ではない。

中央$\alpha$終端では$H=H_0(x)+zH_1(x)+z^2H_2(x)$を用いる。滑らかな先頭三次式のHesse形はArtebani–Dolgachev, *The Hesse pencil of plane cubic curves*, Enseign. Math. (2) 55 (2009), 235–273, DOI [10.4171/LEM/55-3-3](https://doi.org/10.4171/LEM/55-3-3), **掲載版Lemma2.1、pp.239–240**を確認した（著者preprintではLemma1）。適用箇所は標数三でない代数閉体を許す。特異・可約・非被約三次式の八標準形は本稿で初等的に証明する。$x\mapsto x+s z$による$H_1$の偏微分方向の消去と$z$の重み付きスカラー倍を用い、元の有限AS階数条件を各切片へ引き戻すことで、全係数域を次元8以下で被覆し、全通常twist像の上界23を得る。Hesse型十一係数族だけなら、対角$L$を消してから$z$を正規化する七係数切片と二係数零分岐により上界22を得る。[Hesse形の掲載版全文](https://ems.press/content/serial-article-files/44190?nt=1)

正負三重固有値終端の全通常twist像については、FH・CH・CN・QH・PHの零係数や共鳴値を残した有限正規化が、正側で係数次元3以下、負側で4以下の被覆を与える。上の像次元補題と認定済みCH・QH1成分から、全像の次元は正確に18、19となる。これは正負三重終端からの相対自己同型による像次元の計算である。相対自己同型スキーム自体の各既約成分を記述する問題も残る。

これらの係数正規化と上界補題には原稿内の証明があり、今回の独立論理点検を行った。形式証明・人間の共同研究者による確認・外部査読は別である。同じ正規化や上界の先行結果の網羅的な新規性調査は未完であり、大域最大次元24には成分定理による全層の被覆を用いる。

### 負恒等の二成分と原始八乗根の全twist評価

負恒等一交換子24と滑らかなKlein三交換子20の全係数族は、既存の負恒等詳論のONE_EVEN_COMPLETEとTHREE_SMOOTH_KLEIN_COMPLETEに証明がある。今回の成分認定は、その全AS十分性・滑らかな源・固定minorから独立に行う。既存の一般同型商次元9・5だけを成分性の根拠にしない。有限体の非零minorを固定商・核の有理式で標数零へ持ち上げる補題を本文に追加した。族自体の初出性、および全既知族との同定・優先権は未確定である。

Iyudu–Shkarin, *Potential algebras with few generators*, Glasgow Math. J. **62** (2020), S28–S76, [DOI10.1017/S0017089520000233](https://doi.org/10.1017/S0017089520000233) の出版版Theorems1.7/1.8、誌面S32–S35を確認した。三次元二次AS正則のP1–P8とT1–T18は通常graded algebra isomorphismの全表であり、実係数源は高々3次元。原典の除外条件と有限根を保持する。三次トップW3とθは有限minorパッチで選べるので、三重八乗根のg=0拡大で追加係数を増やさない。既存のarXivv1参照番号1.6/1.7は版指定付きとして保持する。これを全twistの一般像上界と合わせ、三重八乗根は正確18、g≠0は≤17、二重八乗根は≤16とする。量子部分のトーラス全射による下界、二重層の実曲線・点による被覆は本稿の証明である。

通常超平面五分岐の全係数包含とPH全16軌道分解は本文の明示六関係・基底変換による。これらの新しい包含、部分像分解、および全モジュライとの関係についての先行研究の網羅的な優先権調査は未完である。

### 非等方CY・負恒等の新しい成分認定と文献依存

[Polishchuk, arXiv:math/0212306v1](https://arxiv.org/pdf/math/0212306v1), *Noncommutative two-tori with real multiplication as noncommutative projective varieties*（2002年12月22日版）のConvention、Proposition2.3、Theorem2.4(a),(c)を一次本文で確認した。この版の番号を用い、出版版の番号を未確認のまま同一視しない。Conventionは§2.1以外で任意の基礎体を許す。滑らかな種数一曲線X、F=O_X、自己同値(L⊗−)∘σ*、degL=4では、数値行列g=[[1,4],[0,1]]、N=2、M=4である。次数一生成条件M≥N+1とKoszul条件M≥N+2を満たし、σが平行移動であることは要求されない。この適用は `CY_RANKTHREE_ELLIPTIC_KOSZUL.tex` の全係数AS十分性を支える。固定分類証明源にある書誌キーは変更せず、現行モジュライ稿で確認版を明示した。

非等方CY三交換子の23成分認定、全通常表示を含むrank15巡回核束、関係成分の有理性は現行稿に証明を置く。普通の四点型の8次元源は既存分類の表示であり、新しい代数族と呼ばない。全通常twist次元23は、退化を含む有限実係数源≤8と全相対Aut像上界から得る。CY c≥3の上界24にも、分類の各十分性・被覆を明示して使う。これらの結論と全既知族の優先権比較は未完である。

負恒等二交換子割線23、冪零旗19、零交換子Jordan(3,1)の16次元四成分も、既存個別分類の全許容係数AS十分性と新しい固定minor認定を分ける。QH3の全twist8成分とPHの追加包含は全係数の基底変換による。W₀の全AS性は本稿内で、アポーラ完全交叉・全次数零化対Z,U・Torスペクトル系列から直接証明した。有限体の低次数階数をKoszul性の代用にしない。BILNの関連表を再確認したが、これら七成分・W₀・包含と全既知族との厳密同定、および新規性・優先権の独立確定は未完である。

### 文献の対象・次元・被覆範囲

| 一次資料・参照箇所 | 利用する内容と限界 |
|---|---|
| Pym, [arXiv:1403.6444v1](https://arxiv.org/pdf/1403.6444v1), Theorem 1.1、Definitions 2.2／2.8、Proposition 2.9、Theorem 2.10 | 複素数上で、可換多項式環の点における Koszul 二次変形の芽のうち、非ねじれ potential をもつ CY 部分芽 $\operatorname{QDef}_0(V)$ を扱う。Proposition 2.9 は unimodular 二次 Poisson 構造の零点での芽との解析的同型を与え、四変数では Theorem 1.1 が六つの既約成分を与える。§3 の表示は各成分の一般点で、成分間の全交わりは決定しない。任意の大域 CY 代数や全 AS4 の分類とは異なる。 |
| Matviichuk–Pym–Schedler, [arXiv:2411.10425v1](https://arxiv.org/pdf/2411.10425v1), §1.3、Definitions 4.5／4.6、Theorem 5.13、Propositions 6.3／6.5 | $q_{ij}=\exp(\lambda_{ij})$ の加法的交代行列 $\lambda$ が余階数一で、指定された weight 条件を満たす generic な $q$-symmetric 代数を出発点に、非 toric な無限小変形の非障害性と解析的量子化を与える。$\operatorname{rank}\lambda=n-1$ は交代行列の階数が偶数であるため変数数 $n$ が奇数を要求する。従って中心的な genericity 仮定は四変数には当てはまらない。cycle がない場合の全パラメータでの Gröbner・Koszul・CY 正則性と、一般の図式についての係数制限も区別する。 |
| Bhatoy–Ingalls, [arXiv:2602.13178v1](https://arxiv.org/html/2602.13178v1), Introduction、Theorem6.1、Question6.2、Remark6.3、Question6.5 | 77既知族のpotential由来不変量を計算し、BILNの45候補成分を39の不変量boxに区別する。全対象被覆や全体次元上界は与えない。Q/V、$S_{d,i}$、Ore Type A1–A3などの同じboxを同一成分と断定することもできない。一般点の比較から通常twist不変性は従わない。 |
| Bhatoy–Ingalls–LaRoche–Nookala, [arXiv:2511.08390v1](https://arxiv.org/html/2511.08390v1), §2.3、§4、Tables1–4、Theorem5.11、Remarks5.12–5.14 | 対象$\mathcal A_4$はHilbert級数$(1+t)^4$のgraded associative Frobenius代数のスタックで、Koszul条件は課さない。入力表の既知AS族と全Frobeniusスタックを区別する。Paraは評価点の源の接空間次元であり、HH²₀・KSは無限小変形の数値である。Table4は45行の像の候補で、Remark5.14は一般点の非同型性・成分相違を未確定とする。Remark5.12のunirationalはrationalと同義でなく、HH²₀を商スタック次元と読まない。Question2.12には本研究の独立稿と本稿の二例が肯定例を与える。Question2.13の存在部は有限終端被覆を入力とする新定理で処理した。最大内部次数の明示は未了。 |
| Belmans, [四次元 AS 正則代数データベース](https://4d-as.ncag.info/about/), About／Explained、[固定版 v1.0.0](https://doi.org/10.5281/zenodo.21296620) | 確認時点で既知56族の一般の成員の表示・不変量を整理する。先行族の所在と具体式の比較に用い、全特殊係数の正則性の出典や全分類の証明には代用しない。 |

Pym の局所変形定理から、任意の CY 代数がこの可換点の芽に含まれることは従わない。本稿で用いる閉係数の全域での十分性は各終端の証明による。BI の77族、45の族の像、39の不変量区分、Belmans の56既知族、本稿の7スペクトル型・38向き付き参照は数えている対象が異なる。有限係数被覆の像が可構成であることからも、既約成分の個数・次元、商モジュライの存在、代表族の最小性は結論しない。これらを求めるには、閉包と族の重複、軌道・安定化群、退化の幾何を別に調べる必要がある。

BILN v1 Proposition 5.1 の「既約閉部分スキームの一点で接空間全射なら成分」という一般命題には、尖点 $V(y^2-x^3)\subset\mathbb A^2$ の原点が反例である。両接空間は $k^2$ だが曲線は $\mathbb A^2$ の成分ではない。原文に対する短い反例証明を研究ノートに保持する。個別の滑らかなパラメータ族の結論を一括して否定せず、成分を主張する箇所では滑らかさ・障害・軌道方向・商表示の仮定を確認する。

BILN v1のC族には入力条件の記載不整合がある。**PDFの掲載p.17 Table1**では体$\mathbb Q(i)$、$h=81/14$、$p=\pm i$と記す一方、**掲載p.25 Table5**のC列は$p^2+p+1=0$を課す。両方をPDF画像でも確認したため、HTML変換だけによる相違ではない。どちらの記載または実計算入力を訂正すべきかは未確認であり、C行は原著Zhang–Zhangの関係・係数条件と計算コードを再照合するまで本稿の成分認定の入力にしない。この不一致から他の全行の数値まで否定しない。[確認した固定版PDF](https://arxiv.org/pdf/2511.08390v1)

Q2.12 の広い文言には既存ノートの非二次 connected-sum 例が既に答える。本研究の二次・graded symmetric・標数二以外の非可換例は、可換二次なら四個の二次正則列で Koszul になる数値域での反例である。固定 Hilbert 級数の二次非可換な既知同型例は確認した検索範囲では見つかっていないが、優先権が確定したとは主張しない。

## Binomial族とOre構造の比較

Vishal Bhatoy, *Binomial Artin–Schelter Regular Algebras and Twisted Monoid Algebras*, arXiv:2611.03989v1（2026-11-02）の[一次HTML本文](https://arxiv.org/html/2611.03989v1)・[PDF](https://arxiv.org/pdf/2611.03989v1)を2026-12-09に照合した。§1は168入力から生成元のS4置換で23代表を選び、§7 Table 2は対応群のH²、§8 Examples 13–15は三つの明示cocycle twist族、Appendix Aは23代表の六関係を与える。§8末尾は既存モジュライ成分への所属比較を今後の課題とする。

Proposition 2はconnected graded **domain**、忠実な群次数、各群次数成分の次元が高々一という仮定から、台モノイド $M$ とcocycleによるtwisted monoid表示を得る。Proposition 3による係数除去・AS性保存には、係数を1にした関係が $M$ を表示し、cocycleが群へ延長し、群次数が通常の次数と整合することを要する。二項表示というだけでこれらを省略しない。

三つの明示族の関係から、次のOre表示を直接得る。全パラメータは非零である。

| 原典 | 三生成元の基底と追加変数の作用 |
|---|---|
| Example 13 | 六係数の量子アフィン四空間。 |
| Example 14 | $B=k\langle x_0,x_1,x_2\rangle/(x_0x_1-px_1x_0,x_0x_2-px_2x_0,x_1x_2-\epsilon x_2x_1)$、$\epsilon^2=1$ に対する $B[x_3;\sigma]$。$\sigma=(q^{-1}x_0,x_2,rx_1)$。$\epsilon^2=1$で三関係を保つ。 |
| Example 15 | 三係数 $(\tau,\tau^{-1},\tau)$ の量子アフィン三空間の $B[x_3;\sigma]$、$\sigma=(x_1,x_2,sx_0)$。三関係を巡回させる。 |

これは原文の六関係から導いた構成上の比較であり、全二十三代表を既存atlasへ同定した結果ではない。二十三は通常の次数付き同型類数・既約成分数ではなく、群cocycleと一自己同型のtwistも異なる。全二十三代表の全係数対応、277成分への個別所属、優先権の確定は残る。

Yassine Ait Mohamed–Asmae El-Baz, *Dual reflection groups of graded Ore extensions*, [arXiv:2611.15830v1](https://arxiv.org/html/2611.15830v1), 2026-11-11のTheorems A–Cも照合した。Theorem AはNoetherな連結次数付き $R$、次数付き自己同型 $\sigma$、次数 $m\ge1$ の斜導分 $\delta$ に対し、$R[t;\sigma,\delta]$、$\deg t=m$ のAS-Gorenstein性・AS正則性を $R$ に下降する。Theorems B–Cは指定Ore構造と整合する有限群次数・余作用を扱い、基底のNoether整域性も仮定する。任意のAS4がOre構造を持つことを示す結果ではなく、本稿の入口へ下降を無条件に適用しない。

## 調査の範囲と未確認箇所

探索には Rogalski, *Artin–Schelter regular algebras*（Contemp. Math. 801 (2024), 195–241）, §§4.1, 5.4, 6, 8、既存書誌、arXiv、著者公開原稿、出版社情報と上記データベースを用い、採用する定理の仮定は各一次本文へ戻って確認した。[Rogalski v2](https://arxiv.org/pdf/2307.03174v2) 2026-12-09にはIngallsの引用先と2025–2026年の中山・超ポテンシャル・Ore・量子対称同値・モジュライ研究を追加調査した。この範囲では、同じHilbert級数の全対象を追加の拡大構造・二重次数・幾何的全射なしで全閉許容係数まで覆う別の完全分類は確認していない。Ingallsの相異なる中山固有値の整域に対する分類と、一般Hopf cocycleによる全対象の同値は明確な先行結果として扱う。文献の不存在、現行原稿の全証明の独立検証、優先権の確定を意味しない。

使用文献のうち、Mori–Smith の2018年訂正本文および ATV 1990 の冒頭以外は未確認である。新たに取り上げた文献で全文を証明入力に用いなかったものは上表に示した。Mori–Smith の原論文 Theorems 3.2／3.3／4.4／4.11／5.5、Corollary 4.9 は本文を直接照合しており、訂正全文の確認状態と混同しない。既知族の最終関係六平面との全係数での個別対応と、38の参照表示の最小性は継続課題である。




