"""Compare literal sparse branch tables without importing evaluator code."""
import ast
from pathlib import Path
ROOT = Path(__file__).resolve().parent
KEYS = {'LOG_BRANCH', 'POLY_BRANCH'}
def tables(path):
    result = {}
    for node in ast.parse(path.read_text()).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            key = node.targets[0]
            if isinstance(key, ast.Name) and key.id in KEYS:
                result[key.id] = ast.literal_eval(node.value)
    assert set(result) == KEYS
    return result
six = tables(ROOT / 'box6_finite.py')
seven = tables(ROOT / 'box7_certificate' / 'box7_finite.py')
for key in sorted(KEYS):
    assert six[key] == seven[key], key
    print(f'{key}: {len(six[key])} sparse entries; exact equality')
