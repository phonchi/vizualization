"""一次性改寫：第二部與保留附錄的舊章連結、章號、附錄代號。只處理下列現行頁面。"""
import re
from pathlib import Path
B = Path('book'); MAP = {}
for new, olds in {'p01_forecast_experiment': '01_forecast_question 02_reading_horus 03_experiment_spec', 'p02_counts_likelihood': '04_poisson_and_sup 05_likelihood_estimation 06_simulation_tests_scores',
  'p03_catalog_statistics': '07_gr_bvalue 08_completeness', 'p04_spatial_baselines': '09_ppe_forecast', 'p05_clustering_intensity': '10_clustering_laws 11_conditional_intensity', 'p06_etas': '12_etas_structure appendix_c_etas',
  'p07_short_term': '13_etas_italy_forecast', 'p08_psi_eepas': '14_psi_precursory_scale 15_eepas_italy_forecast appendix_d_eepas', 'p10_testing': '16_test_number 17_test_space_magnitude 18_test_comparison appendix_e_testing',
  'p11_ensembles_research': '19_ensembles 20_beyond_forecast'}.items():
    for o in olds.split(): MAP[o] = new
CH = {1:1,2:1,3:1,4:2,5:2,6:2,7:3,8:3,9:4,10:5,11:5,12:6,13:7,14:8,15:8,16:10,17:10,18:10,19:11,20:11}
live = [B/f for f in '01_overview.py 02_download.py 03_groundwater.py 04_geomagnetic.py 05_seismic.py 06_gnss.py 07_case_hualien2024.py 08_explore_ideas.md 23_taiwan_outlook.py appendix_a_point_process.md appendix_b_catalog.md appendix_f_hazard.md appendix_g_observations.md'.split()]
for f in live:
    s = o = f.read_text()
    for k, v in MAP.items(): s = re.sub(r'(\{doc\}`(?:[^`<]*<)?)' + k + r'(>?`)', r'\g<1>' + v + r'\2', s)
    s = re.sub(r'^((?:# )?# )(2[1-9])\. ', lambda m: f'{m[1]}{int(m[2])-9}. ', s, flags=re.M)
    s = re.sub(r'第 ?(\d+)(\.\d+)? ?章', lambda m: f'第 {CH[int(m[1])] if int(m[1]) <= 20 else int(m[1])-9} 頁', s)
    s = s.replace('附錄 F', '附錄 C').replace('附錄 G', '附錄 D')
    if s != o: f.write_text(s); print(f.name)
