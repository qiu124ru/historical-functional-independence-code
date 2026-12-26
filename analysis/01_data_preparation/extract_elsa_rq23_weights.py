#!/usr/bin/env python3
"""Extract verified ELSA nurse weights for IC-compatible waves 2, 6, and 8."""
import csv
import os
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
BASE = Path(os.environ.get('ELSA_RAW_DIR', 'data/authorized_raw/ELSA'))
OUT = ROOT / 'outputs' / '过程文件' / 'elsa_rq23_nurse_weights.csv'
SOURCES = {
    '2': (BASE / 'wave2' / 'wave_2_nurse_data_v2.dta', 'w2wtnur'),
    '6': (BASE / 'wave6' / 'wave_6_elsa_nurse_data_v2.dta', 'w6nurwt'),
    # The combined wave 8/9 file supplies the analytic (not grossed) nurse weight.
    '8': (BASE / 'elsa_nurse_w8w9_data_eul.dta', 'w89nurwt_N'),
}
with OUT.open('w', encoding='utf-8-sig', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=['person_id_source','wave','weight','source_variable','source_file'])
    writer.writeheader()
    for wave, (path, weight) in SOURCES.items():
        df = pd.read_stata(path, columns=['idauniq', weight], convert_categoricals=False)
        for pid, value in zip(df['idauniq'], df[weight]):
            if pd.notna(pid) and pd.notna(value) and float(value) > 0:
                writer.writerow({'person_id_source': str(int(pid)), 'wave': wave, 'weight': f'{float(value):.12g}',
                                 'source_variable': weight, 'source_file': path.name})
print(OUT)
