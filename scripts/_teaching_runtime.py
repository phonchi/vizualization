"""Process-local plotting setup for the teaching execution/build commands."""
from pathlib import Path
import os
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def prepare_plotting_environment():
    """Choose a genuinely writable cache before any Matplotlib import occurs."""
    configured = os.environ.get('MPLCONFIGDIR')
    candidates = [Path(configured).expanduser()] if configured else []
    candidates.append(ROOT / 'data' / 'cache' / 'matplotlib')
    for candidate in candidates:
        try:
            candidate.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryFile(dir=candidate):
                pass
        except OSError:
            continue
        os.environ['MPLCONFIGDIR'] = str(candidate.resolve())
        os.environ.setdefault('MPLBACKEND', 'Agg')
        return candidate
    raise RuntimeError('No writable Matplotlib cache; prepare data/cache/matplotlib before execution')


def diagram_pages():
    """展件名稱 → 目前收錄它的頁面（由目錄內的來源檔找出，不寫死章名）。"""
    import re
    import yaml
    toc = yaml.safe_load((ROOT/'book/_toc.yml').read_text())
    found = {}
    for stem in [c['file'] for part in toc['parts'] for c in part['chapters']]:
        source = next((ROOT/'book'/f'{stem}{ext}' for ext in ('.py', '.md') if (ROOT/'book'/f'{stem}{ext}').exists()))
        for name in re.findall(r"show_diagram\(\s*['\"](d\w+)", source.read_text()):
            found.setdefault(name, stem)
    return found
