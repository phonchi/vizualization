#!/usr/bin/env bash
# 草稿預覽：執行指定頁、同步 notebook、建置（不加 -W），輸出警告。用法：preview_pages.sh p08_psi_eepas ...
set -uo pipefail; cd "$(dirname "$0")/.."; [ -n "${IN_HEAVY:-}" ] || exec scripts/heavy.sh "scripts/$(basename "$0")" "$@"
export TEACHING_REPORT_DIR=${TEACHING_REPORT_DIR:-reference/notes/deepen_20261224/build}
mkdir -p "$TEACHING_REPORT_DIR"
.venv/bin/python scripts/execute_teaching_pages.py --in-process "$@" | grep -v "^  cell" | cut -c1-600
[ "${NO_BUILD:-}" ] && exit 0
.venv/bin/python - <<'P'
import yaml
from pathlib import Path
B=Path('book'); c=yaml.safe_load((B/'_config.yml').read_text()); c['execute']['execute_notebooks']='off'
for n,p in c['sphinx']['local_extensions'].items(): c['sphinx']['local_extensions'][n]=str((B/p).resolve())
s=c['sphinx']['config']; s['html_static_path']=[str((B/p).resolve()) for p in s['html_static_path']]
(B/'_build').mkdir(exist_ok=True); (B/'_build/offline_config.yml').write_text(yaml.safe_dump(c,allow_unicode=True,sort_keys=False))
P
.venv/bin/jupyter-book build book --config book/_build/offline_config.yml 2>&1 | grep -E "WARNING|ERROR|succeeded|Finished" | sort | uniq -c | head -40
