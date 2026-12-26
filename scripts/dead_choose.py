"""Select on two tuning workloads only, equal weights in log time.
Use the selected state method unchanged for held-out comparisons.
"""
import json,csv,statistics,math
from pathlib import Path
def score(mode):
    ratios=[]
    for case in ("tune800","tune2000"):
        rows=list(csv.DictReader((Path("results")/(case+".csv")).open()))
        assert all(x["ok"]=="True" and x["meter"]=="True" for x in rows)
        times=lambda m:statistics.median(float(x["wall"]) for x in rows if x["mode"]==m and int(x["rep"])>0)
        ratios.append(times(mode)/times("dev"))
    return ratios+[math.sqrt(math.prod(ratios))]
scores={m:score(m) for m in ("b","c","cf","d")}
best=min(scores,key=lambda m:scores[m][-1])
Path("results/choice.json").write_text(json.dumps(dict(scores=scores,best=best),indent=2))
print("best="+best)
