from cases import *
from difflib import unified_diff
def check():
    failures=[]
    with open(O/'validation.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['case','mode','report_bytes','raw_ncbi_sha256','mapped_ncbi_sha256','output_sha256','equals_raw_ncbi','equals_mapped_ncbi','equals_base','scans_cross','cells','hits','candidates','split_windows','cross_expected','cross_reach_ok','counters_ok'])
        for name in cases:
            raw=path(name,'raw').read_bytes()
            ncbi=path(name,'ncbi').read_bytes()
            base=path(name,'base').read_bytes()
            ref=diag(name,'base')[1:4]
            for mode in MODES:
                output=path(name,mode).read_bytes()
                d=diag(name,mode)
                cross=mode not in ('base','off')
                require=cross and cases[name][2]
                active=(d[0]>0)
                ok=active==require
                counts=(d[1:4]==ref if (not cross or require) else True)
                w.writerow([name,mode,len(output),sha(raw),sha(ncbi),sha(output),int(output==raw),int(output==ncbi),int(output==base),*d,int(require),int(ok),int(counts)])
                if not (ok and counts and output==ncbi and output==base):
                    failures.append((name,mode,ok,counts,output==ncbi,output==base,ref,d))
                    if output!=ncbi:
                        diff=unified_diff(ncbi.decode(errors='replace').splitlines(True),output.decode(errors='replace').splitlines(True),fromfile='ncbi',tofile=mode)
                        (O/(name+'.'+mode+'.diff')).write_text(''.join(diff))
    print(len(cases),'cases,',len(failures),'failures',failures)
    if failures: raise SystemExit(1)
if __name__=='__main__': check()
