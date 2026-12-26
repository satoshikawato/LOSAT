set -eu
case "$1" in
  main1)
    python3 -u lab/run.py main 4 pairwarm 1
    ;;
  main2)
    python3 -u lab/run.py main 4 pairwarm 2
    ;;
  main3)
    python3 -u lab/run.py main 4 pairwarm 3
    ;;
  main4)
    python3 -u lab/run.py main 4 pairwarm 4
    ;;
  main5)
    python3 -u lab/run.py main 4 pairwarm 5
    ;;
  AP027078)
    python3 -u lab/run.py AP027078 4 perf 10
    python3 -u lab/run.py AP027078 4 check
    python3 -u lab/run.py AP027078 4 audit
    python3 -u lab/run.py AP027078 4 diag --modes dev
    ;;
  AP027131)
    python3 -u lab/run.py AP027131 4 perf 10
    python3 -u lab/run.py AP027131 4 check
    python3 -u lab/run.py AP027131 4 audit
    python3 -u lab/run.py AP027131 4 diag --modes dev
    ;;
  real)
    python3 -u lab/run.py real 4 perf 10
    python3 -u lab/run.py real 4 check
    python3 -u lab/run.py real 4 audit
    python3 -u lab/run.py real 4 diag --modes dev
    ;;
  biased)
    python3 -u lab/run.py biased 4 perf 10
    python3 -u lab/run.py biased 4 check
    python3 -u lab/run.py biased 4 audit
    python3 -u lab/run.py biased 4 diag --modes dev
    ;;
  auditO)
    python3 -u lab/run.py main 4 auditO
    ;;
  auditS)
    python3 -u lab/run.py main 4 auditS
    ;;
  auditV1)
    python3 -u lab/run.py main 4 auditV1
    ;;
  auditV2)
    python3 -u lab/run.py main 4 auditV2
    ;;
  maincheck)
    python3 -u lab/run.py main 4 check
    ;;
  db)
    python3 -u lab/run.py mainlosat 4 single
    python3 -u lab/run.py medium 16 single
    ;;
  one)
    python3 -u lab/run.py main 1 pair 1
    ;;
  many)
    python3 -u lab/run.py main 16 pair 2
    python3 -u lab/run.py main 4 diag --modes dev
    ;;
  q2)
    python3 -u lab/run.py q2 4 single
    ;;
  d2)
    python3 -u lab/run.py d2 4 single
    ;;
  both)
    python3 -u lab/run.py both 4 single
    ;;
  short0)
    python3 -u lab/run.py tiny 1 check
    python3 -u lab/run.py edge 1 check
    python3 -u lab/run.py mixed 1 check
    python3 -u lab/run.py tiny 1 audit
    python3 -u lab/run.py edge 1 audit
    python3 -u lab/run.py mixed 1 audit
    ;;
  short1)
    python3 -u lab/run.py real 1 check
    python3 -u lab/run.py biased 1 check
    python3 -u lab/run.py ambiguous 1 check
    python3 -u lab/run.py mask 1 check
    python3 -u lab/run.py ambiguous 1 audit
    python3 -u lab/run.py mask 1 audit
    ;;
  short2)
    python3 -u lab/run.py random0 1 check
    python3 -u lab/run.py random1 1 check
    python3 -u lab/run.py random2 1 check
    python3 -u lab/run.py random0 1 audit
    python3 -u lab/run.py random1 1 audit
    python3 -u lab/run.py random2 1 audit
    ;;
  ramdev)
    python3 -u lab/run.py main 4 ram --modes dev
    ;;
  ramO)
    python3 -u lab/run.py main 4 ram --modes O
    ;;
  ramS)
    python3 -u lab/run.py main 4 ram --modes S
    ;;
  ramV1)
    python3 -u lab/run.py main 4 ram --modes V1
    ;;
  ramV2)
    python3 -u lab/run.py main 4 ram --modes V2
    ;;
esac
