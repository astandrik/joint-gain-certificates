"""Load a pinned public workbook with openpyxl, independent of the XML readouts."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from openpyxl import load_workbook

def extract(path):
    want='6d3855d74fc17f9103b75a19ffd691fb5e41b13a6ea8809bed27b57c5b2b80fa'
    assert sha256(path.read_bytes()).hexdigest()==want
    w=load_workbook(path,data_only=True,read_only=True)
    assert w.sheetnames==['Data','Key']
    cols=w['Data'].values
    assert list(next(cols))[:7]==['Trial','Cohort','Lifespan (days since L4)',
         'Frequency (number of individuals)','Censor (1)','H-span (days)','G-span (Days)']
    key=dict(w['Key'].values)
    assert key['e1370']=='daf-2(e1370)' and key['N2']=='wild-type'
    records={}
    for row,(trial,group,L,count,status,H,G,_) in enumerate(cols,2):
        if trial not in (4,5,6):
            continue
        assert count==1 and status in [0,1] and H+G==L and 0<=H<=L<=120
        assert all(type(v)==int for v in [L,status,H,G])
        records.setdefault(str(trial),{}).setdefault(group,[]).append([row,L,H,status])
    w.close()
    assert all(len(v)==24 for v in records.values()) and len(records)==3
    return records

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(extract(Path(sys.argv[1])),separators=(',',':')))
