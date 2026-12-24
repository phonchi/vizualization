"""以同一組 Biondini 2023 Table 3（EEPAS-NW、等權重）參數，比對 PyEEPAS 與教學實作的 PPE／EEPAS 預報。

用 .venv 執行；PyEEPAS 端以 venv_pyeepas 子行程執行。輸出 data/cache/experiments/pyeepas_table3_nw/。
"""
from pathlib import Path
import json, os, subprocess, sys
import numpy as np
from scipy.io import loadmat
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
import gdms_toolkit.italy_models as im
SRC = ROOT/'data/cache/upstream/PyEEPAS_3bc8b258'; PY = ROOT/'data/cache/research_env/venv_pyeepas/bin/python'
OUT = ROOT/'data/cache/experiments/pyeepas_table3_nw'; OUT.mkdir(parents=True, exist_ok=True)
RES = SRC/'results_table3_nw'; RES.mkdir(exist_ok=True)
cfg = json.loads((SRC/'config_italy_reproduce.json').read_text())
cfg['resultsDir'] = RES.name; cfg['modelParams']['weightFlag'] = 0
(SRC/'config_table3_nw.json').write_text(json.dumps(cfg, indent=1))
P, E = im.PARAMS['PPE'], im.PARAMS['EEPAS']
(RES/'Fitted_par_PPE_1990_2012.csv').write_text(f"a,d,s,ln_likelihood\n{P['a']},{P['d']},{P['s']},0\n")
(RES/'Fitted_par_aftershock_1990_2012.csv').write_text('v,k,ln_likelihood\n0.6,0.2,0\n')   # 等權重時不使用
(RES/'Fitted_par_EEPAS_1990_2012.csv').write_text('am,bm,Sm,at,bt,St,ba,Sa,u,ln_likelihood\n' + ','.join(
    str(E[k]) for k in ('aM', 'bM', 'sM', 'aT', 'bT', 'sT', 'bA', 'sA', 'mu')) + ',0\n')
env = dict(os.environ, NUMBA_NUM_THREADS='6', OPENBLAS_NUM_THREADS='1', MPLBACKEND='Agg')
rerun = '--rerun' in sys.argv or len(list(RES.glob('PREVISIONI_3m_*.mat'))) < 2   # 約 2.5 分鐘；已有輸出就只比對
with (OUT/'run.log').open('a') as log:
    for script in ('ppe_make_forecast.py', 'eepas_make_forecast.py') if rerun else ():
        subprocess.run([PY, script, '--config', 'config_table3_nw.json', '--ppe-ref-mag', 'mT'],
                       cwd=SRC, env=env, stdout=log, stderr=log, check=True)
report = {'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=SRC, text=True).strip()}
for model in ('PPE', 'EEPAS'):
    mat = loadmat(next(RES.glob(f'PREVISIONI_3m_{model}_*.mat')))
    a = next(v for k, v in mat.items() if k.startswith('PREVISIONI_3m'))[:, 1:].reshape(-1, 25, 177).transpose(0, 2, 1)
    b = im.get_forecast(model)
    cell = np.abs(a.sum((0, 2)) / b.sum((0, 2)) - 1)
    report[model] = {'windows': [a.shape[0], b.shape[0]], 'pyeepas_total': float(a.sum()), 'teaching_total': float(b.sum()),
                     'max_rel_diff_cell_total': float(cell.max()),
                     'max_rel_diff_window': float(np.abs(a.sum((1, 2))/b.sum((1, 2))-1).max()) if a.shape == b.shape else None}
(OUT/'result.json').write_text(json.dumps(report, indent=2)); print(json.dumps(report, indent=2))
