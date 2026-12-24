"""執行 book/_code/*.py，將標準輸出存成同名 .out（頁面以 literalinclude 同時引入兩者）。

用法：python scripts/run_code_examples.py [檔名前綴 ...]；檔名含 _pyeepas 者用 Python 3.10 環境，其餘用研究環境。
每支上限 120 秒，總記憶體 4 GB；一次一支（經 heavy.sh 排隊）。沒有改動的程式（以雜湊判斷）不重跑，加 --force 全部重跑。
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import fcntl, hashlib, json, os, resource, subprocess, sys, time
if 'IN_HEAVY' not in os.environ: os.execv(str(Path(__file__).resolve().parent/'heavy.sh'), ['heavy.sh', sys.executable, os.path.abspath(__file__), *sys.argv[1:]])
ROOT = Path(__file__).resolve().parents[1]; CODE = ROOT/'book/_code'; ENV = ROOT/'data/cache/research_env'
STATE = CODE/'_runs.json'; args = [a for a in sys.argv[1:] if not a.startswith('--')]; force = '--force' in sys.argv
state = json.loads(STATE.read_text()) if STATE.exists() else {}
def cap(): resource.setrlimit(resource.RLIMIT_AS, (6*1024**3,)*2)
def run(path):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()[:16]; out = path.with_suffix('.out')
    if not force and out.exists() and state.get(path.stem, {}).get('sha') == digest: return path.stem, None, 'unchanged'
    py = ENV/('venv_pyeepas' if '_pyeepas' in path.stem else 'venv')/'bin/python'
    env = dict(os.environ, PYTHONPATH=str(ROOT), OPENBLAS_NUM_THREADS='2', MPLBACKEND='Agg', PYTHONWARNINGS='ignore')
    began = time.time()
    try: r = subprocess.run([py, str(path)], cwd=ROOT, env=env, capture_output=True, text=True, timeout=120, preexec_fn=cap)
    except subprocess.TimeoutExpired: return path.stem, None, 'TIMEOUT'
    if r.returncode: return path.stem, None, 'FAILED\n' + r.stderr[-1500:]
    out.write_text(r.stdout.rstrip() + '\n'); return path.stem, dict(sha=digest, seconds=round(time.time()-began, 1)), 'ok'
files = [p for p in sorted(CODE.glob('p*.py')) if not args or any(p.name.startswith(a) for a in args)]
bad = 0
with ThreadPoolExecutor(1) as pool:
    for name, row, status in pool.map(run, files):
        if row: state[name] = row
        bad += status not in ('ok', 'unchanged'); print(name, status, row or '')
new = {n: state[n] for n in state if any(n == p.stem for p in files)}
with open(ENV/'runs.lock', 'w') as lock:                 # 多人平行撰寫時，只更新自己的列
    fcntl.flock(lock, fcntl.LOCK_EX)
    merged = json.loads(STATE.read_text()) if STATE.exists() else {}; merged.update(new)
    tmp = STATE.with_suffix('.tmp'); tmp.write_text(json.dumps(dict(sorted(merged.items())), indent=1) + '\n'); tmp.replace(STATE)
raise SystemExit(bool(bad))
