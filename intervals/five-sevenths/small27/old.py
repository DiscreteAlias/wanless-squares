"""Optional replay of the Uniform small-interval witnesses. Supply the uniform directory as argv[1]."""
import json, sys, importlib.util
from pathlib import Path
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Please run with assertions enabled")
p = Path(sys.argv[1]).resolve()
sys.path.insert(0,str(p))
import verify as original
data = original.law.build()
cases = json.loads((p/'cases.json').read_text())
regions = {key:[] for key in ('high','low','coarse','fine')}
checks = 0
for case in cases:
    if case['name'] not in regions or F(case['hi'])>F(1,2):
        continue
    (large,key),interval,number = original.test(data,case)
    assert not large
    regions[key].append(interval)
    checks += number
for key, pieces in regions.items():
    endpoint = F(3,7)
    for left,right in sorted(pieces):
        assert left==endpoint and left<right
        endpoint=right
    assert endpoint==F(197,400)
print('Closed coverage', checks, 'coefficients')
spec = importlib.util.spec_from_file_location('fixed',p/'fifth26/verify.py')
fixed = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixed)
for row in fixed.table:
    fixed.verify(data,*row)
print('Two fifths 10530 orbit and corner tests')
