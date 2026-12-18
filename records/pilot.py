import argparse, ctypes, csv, math, os, platform, random, statistics, subprocess, sys, time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument('--source', default='matmul.c')
p.add_argument('--label', default='baseline')
p.add_argument('--output', default='pilot_results.csv')
p.add_argument('--compiler', default='gcc')
a = p.parse_args()
if not a.label.replace('_','').replace('-','').isalnum():
    sys.exit('Label must contain only letters, digits, underscores or hyphens')
lib = Path.cwd() / (f'pilot_{a.label}.dll' if os.name == 'nt' else f'pilot_{a.label}.so')
cmd = [a.compiler, '-O2', '-std=c11', '-shared', a.source, '-o', str(lib)]
if os.name != 'nt': cmd.insert(4, '-fPIC')
print('Compiling:', ' '.join(cmd), flush=True)
subprocess.run(cmd, check=True)
fn = ctypes.CDLL(str(lib)).matmul
ptr = ctypes.POINTER(ctypes.c_double)
fn.argtypes = [ptr, ptr, ptr, ctypes.c_int]
fn.restype = None

def inputs(n, seed):
    r = random.Random(seed)
    return ([r.uniform(-2, 2) for _ in range(n*n)], [r.uniform(-2, 2) for _ in range(n*n)])

def invoke(n, x, y):
    arr = ctypes.c_double * (n*n)
    aa, bb, cc = arr(*x), arr(*y), arr(*([123.0]*(n*n)))
    fn(aa, bb, cc, n)
    return list(cc)

# Explicit independent reference, including odd sizes and overwrite check.
for n in (1, 3, 7, 16, 31):
    x, y = inputs(n, 1000+n)
    got = invoke(n, x, y)
    ref = [math.fsum(x[i*n+k]*y[k*n+j] for k in range(n)) for i in range(n) for j in range(n)]
    for i, (v, expected) in enumerate(zip(got, ref)):
        if not math.isfinite(v) or not math.isclose(v, expected, rel_tol=1e-9, abs_tol=1e-9):
            sys.exit(f'FAIL n={n} index={i} got={v} expected={expected}; timing skipped')
print('Correctness checks passed (sizes 1, 3, 7, 16, 31).', flush=True)
rows=[]
for n in (64, 128, 192):
    x,y=inputs(n,2000+n)
    arr=ctypes.c_double*(n*n)
    aa,bb,cc=arr(*x),arr(*y),arr()
    fn(aa,bb,cc,n)
    samples=[]
    for _ in range(7):
        t=time.perf_counter_ns(); fn(aa,bb,cc,n); samples.append((time.perf_counter_ns()-t)/1e6)
    for trial,ms in enumerate(samples,1): rows.append([a.label,n,trial,ms,statistics.median(samples)])
    print(f'n={n}: median {statistics.median(samples):.3f} ms')
with open(a.output,'w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['label','n','trial','milliseconds','median_ms']); w.writerows(rows)
print('System:', platform.platform(), platform.processor())
print('Saved:', a.output)
