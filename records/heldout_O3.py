import ctypes, csv, hashlib, json, math, os, platform, random, secrets, statistics, subprocess, sys, tempfile, time
from pathlib import Path

SOURCES = {'baseline': 'matmul.c', 'A2': 'attempt_A2.c', 'B2': 'attempt_B2.c'}
SIZES = (65, 129, 193)
REPEATS = 11
root = Path.cwd()
missing = [v for v in SOURCES.values() if not (root/v).is_file()]
if missing:
    sys.exit('Missing files in this folder: ' + ', '.join(missing))
seed = secrets.randbits(64)
rng = random.Random(seed)
meta = {'seed': seed, 'sizes': SIZES, 'repeats': REPEATS, 'tolerance': 'abs_tol=1e-9, rel_tol=1e-9', 'platform': platform.platform(), 'processor': platform.processor(), 'compiler': subprocess.check_output(['gcc','--version'], text=True).splitlines()[0], 'flags': '-O3 -std=c11 -shared (A2 may include source-level optimization pragmas)', 'sha256': {k: hashlib.sha256((root/v).read_bytes()).hexdigest() for k,v in SOURCES.items()}, 'correctness': {}}
rows = []
with tempfile.TemporaryDirectory(prefix='hpc_eval_', ignore_cleanup_errors=True) as tmp:
    libs, funcs = {}, {}
    for name, source in SOURCES.items():
        lib = Path(tmp) / (name + ('.dll' if os.name == 'nt' else '.so'))
        cmd = ['gcc','-O3','-std=c11','-shared'] + ([] if os.name == 'nt' else ['-fPIC']) + [str(root/source),'-o',str(lib)]
        subprocess.run(cmd, check=True)
        libs[name] = ctypes.CDLL(str(lib))
        funcs[name] = libs[name].matmul
        funcs[name].argtypes = [ctypes.POINTER(ctypes.c_double)] * 3 + [ctypes.c_int]
        funcs[name].restype = None
    for n in SIZES:
        print('Checking size',n,'against independent reference...',flush=True)
        x = [rng.uniform(-2,2) for _ in range(n*n)]
        y = [rng.uniform(-2,2) for _ in range(n*n)]
        # Independent per-cell dot products; the values are fixed for all candidates.
        ref = [math.fsum(x[i*n+k]*y[k*n+j] for k in range(n)) for i in range(n) for j in range(n)]
        arr = ctypes.c_double * (n*n)
        aa,bb = arr(*x),arr(*y)
        outputs = {name: arr(*([float('nan')]*(n*n))) for name in SOURCES}
        valid = []
        for name in SOURCES:
            funcs[name](aa,bb,outputs[name],n)
            fails = sum(not math.isfinite(v) or not math.isclose(v, ref[i], rel_tol=1e-9, abs_tol=1e-9) for i,v in enumerate(outputs[name]))
            meta['correctness'][f'{name}_{n}'] = {'passed': fails == 0, 'failed_cells': fails}
            print(f'  {name}: '+('PASS' if fails == 0 else f'FAIL ({fails} cells)'),flush=True)
            if fails == 0: valid.append(name)
        # Each candidate gets one warmup; shuffle order each round.
        for name in valid: funcs[name](aa,bb,outputs[name],n)
        for trial in range(1,REPEATS+1):
            order = valid[:]; rng.shuffle(order)
            for position,name in enumerate(order,1):
                t=time.perf_counter_ns(); funcs[name](aa,bb,outputs[name],n); ns=time.perf_counter_ns()-t
                rows.append({'size':n,'round':trial,'position':position,'program':name,'milliseconds':ns/1e6})
        for name in valid:
            vals=[r['milliseconds'] for r in rows if r['size']==n and r['program']==name]
            print(f'  {name} median: {statistics.median(vals):.4f} ms',flush=True)
with open('heldout_results.csv','w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=['size','round','position','program','milliseconds']); w.writeheader(); w.writerows(rows)
with open('heldout_metadata.json','w',encoding='utf-8') as f: json.dump(meta,f,indent=2)
print('Saved heldout_results.csv and heldout_metadata.json')


