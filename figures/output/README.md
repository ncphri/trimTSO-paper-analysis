# output/ 図表一覧（生成 2026-12-10・図表生成レーン）

すべて上位ディレクトリのスクリプト（`*_real.py` / `*_gen.py` / `table2_tests_real.py`）で再生成可能。
実行 Python = `/home/takahashi/.hermes/installs/bdc60af16c0d3860/environments/9e7d61efaba64738b7096fb7909b1f6f/venv/bin/python3`（matplotlib 3.11.2・Agg）。
数値はすべて notes/・tsv の verbatim 転記（各スクリプト冒頭に転記元コメント）。

## 図（各 PDF / SVG / PNG の 3 形式・English・青/オレンジ系＝色覚配慮）
| ファイル | 内容 | 生成スクリプト |
|---|---|---|
| fig1_junction_types.{pdf,svg,png} | 図1 = (a) 結合部断片の型（SMART-9N・A 型 66.7%・C_suf 63.3% が primer25 25bp 境界）＋ (b) cutadapt（x10 -O 13 -e 0.1）で切れない仕組み＋結果コールアウト（16,378 本・P 100% 除去・−89.1%） | fig1_junction_types_real.py |
| fig2_window_residual_persample.{pdf,svg,png} | 図2 = Set B 10 ＋ 未使用 3 の window-residual%（対応付き・log・x10 vs P・x11 灰色破線補助）。データ = metrics77.tsv（ourwin・ext77）。群集計突合: SetB x10 1.1935 / P 0.1551・未使用3 x10 1.3474 / P 0.1504（reaggr §1 と一致・スクリプトが assert 検証） | fig2_window_residual_persample.py |

注: metrics77.tsv の group 列では Set B 共有 7 が orig10 側に収録されているため、図2 は
「orig10 −（陰性対照 20220010/11/12）＋ setB ＋ unused3」で Set B 10 を構成（スクリプトコメント参照）。

## 表（.tex・\label 付き・paper/ から \input 想定）
| ファイル | \label | 内容 | 生成スクリプト |
|---|---|---|---|
| table1.tex | tab:real_types | 表1 = 実データ型別割合（res13 4,550,561＝52.79%）・x10 残存型別・終端結合部断片残存（x10 91,796→trimTSO 0）・16,378 内訳・trimTSO 除去 100.00%（types §1/§2/§3） | table1_real_types_gen.py |
| table2.tex | tab:narrowed_primary | 表2 = 主要検定 3 セル＋効果量（凍結除去前値）＋感度分析（types §4） | table2_tests_real.py（親作成・本レーンは実行のみ） |
| tableS_recompute66.tex | tab:recompute | 補足 = 除去後再現値 1 表（reproduction_table66.md） | table2_tests_real.py（同上） |
| tableS_synth.tex | tab:synth | 補足 = 合成データ型別精度（overall 主・combined% 主/exact% 括弧・3 pool）・「合成での M 改善は主張に使わない」注記・a0 分解（7,824 = 7,467+357 等） | tableS_synth_gen.py |
| tableS_negstruct.tex | tab:negstruct | 補足 = 陰性対照＋偶然一致＋座位分布＋primer25 構造 1 表（smart9n §1–§5）＋ S13_R1 注記文案（ext64） | tableS_negstruct_gen.py |
| tableS_osweep.tex | tab:osweep | 補足 = -O スイープ（x10 3 行＋x11 9 行・3 軸）・-O/-e 分離不能注記・k4〜12 appendix 限定（osweep 61 / x11osweep 63） | tableS_osweep_gen.py |
| tableS_external.tex | tab:ext8arm / tab:ext3metrics / tab:extratio / tab:extindep / tab:exttrim | 補足 = 外部検証（8 arm 表 56 行＝comparison9.tsv 整形（reframe 後）・3 指標表＝metrics3.tsv・比表＋exact13 比要約＝ratio3.tsv・独立性 metadata＝independence73.tsv・誤切断上界＋ONT 約 2 倍機構ノート＝overtrim/onttrim） | tableS_external_gen.py |
| tableS_timing.tex | tab:timing / tab:timingdown | 補足 = 実行時間（1.752/1.753/1.844/1.815・pairfix 908→16 秒）＋ kraken2 classified TOST 1 行＋ QUAST auN 1 行/arm（speedM/speedP/summary/pairfix/eval_design §5-4/mastertable/handoff） | tableS_timing_gen.py |

## 未記録項目
本レーンの範囲で「ノートに数値なし」＝未記載（補完しない）は tableS_osweep の x10 9 段階うち
BRIEF 指定の 3 行以外（完全な値は .32 上 tsv 参照と明記済み）。他は全行 verbatim。
