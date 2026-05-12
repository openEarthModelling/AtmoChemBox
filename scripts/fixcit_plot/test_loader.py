"""Quick manual validation script for icarus_loader.py — not a pytest test."""
from pathlib import Path
from icarus_loader import load_icarus_file

data_dir = Path('/home/zhangfan/Project/20251130_KPP2Cantera/KPP2Cantera/REPOS/cantera-simulator/data/fixcit/d789025/Datasets')
result = load_icarus_file(data_dir / 'DataSet_1216_RHTO3NOx.txt')
print('Columns:', list(result['data'].columns))
print('Shape:', result['data'].shape)
print('First row:', result['data'].iloc[0].to_dict())
