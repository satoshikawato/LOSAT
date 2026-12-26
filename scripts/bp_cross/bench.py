"""Sequential interleaved timing. One warm-up, three measured rounds. No timing diagnostics in timed searches."""
from cases import *
import statistics, resource, tempfile, time
def timed(name,mode,rep,pos):
    cmd, e = command(name,mode)
    r0=resource.getrusage(resource.RUSAGE_CHILDREN)
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        tick=time.perf_counter_ns()
        p=subprocess.Popen(cmd,stdout=out,stderr=err,env=e)
        pid,status,ru=os.wait4(p.pid,0)
        wall=time.perf_counter_ns()-tick
        p.returncode=os.waitstatus_to_exitcode(status)
        out.seek(0); data=out.read(); err.seek(0); logs=err.read()
    if p.returncode:raise RuntimeError((name,mode,logs[:200]))
    ref=path(name,'ncbi').read_bytes()
    if data!=ref:raise RuntimeError(('report mismatch',name,mode))
    return [name,rep,pos,mode,wall,round(1e9*(ru.ru_utime+ru.ru_stime)),ru.ru_maxrss,ru.ru_nivcsw,sha(data)]
def main():
    keys=sys.argv[1:] or perf
    with open(O/'trials.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['case','round','order','mode','wall_ns','cpu_ns','maxrss_kib','involuntary_switches','report_sha256'])
        for i,name in enumerate(keys):
            # Rotate the starting mode with the case. Reverse order in round 2.
            order=MODES[i%len(MODES):]+MODES[:i%len(MODES)]
            for rep,row in enumerate([order,order,order[::-1],order[2:]+order[:2]]):
                for k,mode in enumerate(row):
                    result=timed(name,mode,rep,k+1)
                    w.writerow(result); f.flush()
                    print(name,rep,mode,*(round(v/1e9,4) for v in result[4:6]),result[6],flush=True)
if __name__=='__main__':main()
