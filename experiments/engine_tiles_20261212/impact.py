"""Compare each build only with the two programs measured beside it."""
from pathlib import Path
from series import readseries,ORDER,TITLES
from statistics import median
import json

def result(path):
    data,_=readseries(Path(path))
    print(path)
    print("NCBI odds, pass, dev passed, wall gain, RSS gain, interval winners, interval losers")
    def row(c):return data[c][0]
    def stat(c,arm,key='wall',i=0):return row(c)['stats'][arm][key][i]
    def ratio(c,k):return stat(c,'D',k)/stat(c,'L',k)
    def passed(c,arm):
        r=row(c)
        return (r['match1_'+arm] and r['match1_N'] and r['rows']>0 and
            stat(c,'N')>=2*stat(c,arm) and stat(c,'N','rss')>stat(c,arm,'rss'))
    def wins(c,a,b):return stat(c,a,'wall',2)<stat(c,b,'wall',1)
    for c in ORDER:
        assert row(c)['pass_all']==passed(c,'L')
        print(c,row(c)['speed'],passed(c,'L'),passed(c,'D'),round(ratio(c,'wall'),4),round(ratio(c,'rss'),4),wins(c,'L','D'),wins(c,'D','L'))
    print('achieved',*[TITLES[c] for c in ORDER if passed(c,'L')])
    print('new',*[TITLES[c] for c in ORDER if passed(c,'L') and not passed(c,'D')])
    print('lost',*[TITLES[c] for c in ORDER if passed(c,'D') and not passed(c,'L')])
    print('median',median(ratio(c,'wall') for c in ORDER))
    print('faster',*[TITLES[c] for c in ORDER if wins(c,'L','D')])
    print('slower',*[TITLES[c] for c in ORDER if wins(c,'D','L')])
    print('simultaneous',*[TITLES[c] for c in ORDER if ratio(c,'wall')>1 and ratio(c,'rss')>1])
    print('rows',sum(row(c)['rows'] for c in data))

if __name__=='__main__':
    for name in ('measurements.json','large.json'):
        result(Path(__file__).with_name(name))
