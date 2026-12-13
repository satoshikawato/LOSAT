# 検索処理の変更別比較

B は[基準版](https://github.com/satoshikawato/LOSAT/commit/f93ab23)、P は[全変更を含む版](https://github.com/satoshikawato/LOSAT/commit/8b4976e)。Q と R は [4acc4e3](https://github.com/satoshikawato/LOSAT/commit/4acc4e3) から[個別にビルドした](https://github.com/satoshikawato/LOSAT/actions/runs/49092731675)。Q は B に [PSI 関連の変更](https://github.com/satoshikawato/LOSAT/commit/fd47e58)だけを適用した版、R は TBLASTX のシード走査を基準版に戻した版。

NCBI BLAST+ は1スレッドで照合用に実行した。各版の予熱1回と計測3回について、標準出力（outfmt 6）の SHA-256、行数、バイト数を照合した。入力名のリンクから実行ログを確認できる。[測定記録](isolate.json)

## 出力と速度比

速度比は同じジョブ内の経過時間の中央値を割った値。B/Q が1を超えると Q が B より速い。出力に差がある行では速度比を示さない。NCBI との速度比較は対象外。

|入力・検索|NCBI 行数|照合|B/Q|B/R|R/P|CPU|
|---|---:|---|---:|---:|---:|---|
|[合成 A · TBLASTX](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805632)|3,635|一致|0.9985×|0.9942×|0.9445×|AMD EPYC 7763 64-Core Processor|
|[合成 A · PSI-BLAST](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805594)|1,152|一致|1.1433×|1.1417×|1.0007×|AMD EPYC 7763 64-Core Processor|
|[合成 A · DELTA-BLAST](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805613)|390|一致|1.0120×|1.0124×|0.9973×|AMD EPYC 7763 64-Core Processor|
|[合成 B · TBLASTX](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805681)|20,626|一致|1.0008×|0.9882×|0.9103×|AMD EPYC 9V45 96-Core Processor|
|[合成 B · PSI-BLAST](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805571)|1,536|一致|1.1290×|1.1145×|1.0080×|AMD EPYC 7763 64-Core Processor|
|[合成 B · DELTA-BLAST](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805345)|782|一致|1.0075×|1.0139×|0.9968×|AMD EPYC 7763 64-Core Processor|
|[ゼブラフィッシュ · TBLASTX](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805476)|70,886|一致|0.9994×|1.0023×|0.8440×|Intel(R) Xeon(R) 6975P-C|
|[ゼブラフィッシュ · PSI-BLAST](https://github.com/satoshikawato/LOSAT/actions/runs/49095296369/job/151020805469)|76,473|一致|1.3557×|1.3609×|1.0004×|Intel(R) Xeon(R) 6975P-C|

## 経過時間（秒）

4スレッドで計測した3回の中央値。

|入力・検索|B|Q|R|P|
|---|---:|---:|---:|---:|
|合成 A · TBLASTX|2.360|2.364|2.374|2.514|
|合成 A · PSI-BLAST|19.417|16.983|17.007|16.996|
|合成 A · DELTA-BLAST|11.917|11.776|11.771|11.803|
|合成 B · TBLASTX|21.928|21.911|22.189|24.376|
|合成 B · PSI-BLAST|37.745|33.432|33.866|33.596|
|合成 B · DELTA-BLAST|31.466|31.233|31.034|31.132|
|ゼブラフィッシュ · TBLASTX|16.657|16.666|16.618|19.689|
|ゼブラフィッシュ · PSI-BLAST|30.187|22.267|22.182|22.174|

## ピーク RSS（MiB）

4スレッドで計測した3回の中央値。

|入力・検索|B|Q|R|P|
|---|---:|---:|---:|---:|
|合成 A · TBLASTX|26.4|25.8|26.4|27.9|
|合成 A · PSI-BLAST|24.0|26.7|26.8|26.7|
|合成 A · DELTA-BLAST|503.0|503.1|503.1|503.0|
|合成 B · TBLASTX|33.2|33.2|31.4|33.7|
|合成 B · PSI-BLAST|24.2|27.0|26.5|26.7|
|合成 B · DELTA-BLAST|503.2|502.9|503.0|503.0|
|ゼブラフィッシュ · TBLASTX|56.1|57.2|52.3|52.5|
|ゼブラフィッシュ · PSI-BLAST|29.5|34.0|34.1|34.2|
