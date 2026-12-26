"""Optional isolated LOSAT_TIMING rerun. A thread-summed phase estimate, restricted to 1 thread."""
from cases import *
from statistics import median
def phases():
    ids=['one','four','twelve','mid','dense','ecoli']
    with (O/'phase.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['case','round','mode','scan_ms','total_ms','wall_ms','cpu_ms','cells','hits','candidates','splits','sha256'])
        for i,k in enumerate(ids):
            order=['off','direct','defer','small']
            for j in range(4):
                for m in order:
                    cmd,en=command(k,m,True)
                    import time,resource
                    r0=resource.getrusage(resource.RUSAGE_CHILDREN)
                    t=time.perf_counter_ns()
                    p=subprocess.run(cmd,env=en,capture_output=True,check=True)
                    t=time.perf_counter_ns()-t
                    r=resource.getrusage(resource.RUSAGE_CHILDREN)
                    assert p.stdout==path(k,'ncbi').read_bytes()
                    log=p.stderr.decode()
                    scan=re.findall(r'blastp_scan_ungapped: ([\d.]+)s',log)
                    total=re.findall(r'blastp_total: ([\d.]+)s',log)
                    assert scan and total
                    vals=([*map(int,re.findall(r'x_bpdiag: mode=\S+ cells=(\d+) batched_hits=(\d+) candidates=(\d+)',log)[0]),0]
                        if m=='off' else list(map(int,re.findall(r'bp_cross: mode=\S+ scans=\d+ cells=(\d+) hits=(\d+) candidates=(\d+) splits=(\d+)',log)[0])))
                    assert vals[:3]==diag(k,'off')[1:4]
                    w.writerow([k,j,m,round(1000*sum(map(float,scan))),round(1000*sum(map(float,total))),round(t/1e6,3),
                        round(1e3*(r.ru_utime+r.ru_stime-r0.ru_utime-r0.ru_stime),3),*vals,sha(p.stdout)])
                    f.flush()
                order=order[1:]+order[:1]
            print(k,flush=True)
if __name__=='__main__':phases()
