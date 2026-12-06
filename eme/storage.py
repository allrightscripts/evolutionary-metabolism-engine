from pathlib import Path
import csv
import json
import numpy as np


def destination(path):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    for i in range(100000):
        candidate=path if i==0 else path.with_name(f"{path.name}_{i:03}")
        try:
            candidate.mkdir()
            return candidate
        except FileExistsError:
            continue
    raise FileExistsError(path)


def write_json(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf-8")


def table(path,rows):
    if rows:
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open("w",newline="",encoding="utf-8") as f:
            writer=csv.DictWriter(f,fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)


def segment(path,idx,times,states,net,b):
    folder=path/"segments"
    folder.mkdir(exist_ok=True)
    spatial=dict(lengths=b.lengths,grid_shape=b.grid)
    spatial.update({f"axis_{i}":x for i,x in enumerate(b.axes)})
    if b.d==1:
        spatial.update(x=b.x,length=b.L)
    np.savez_compressed(folder/f"segment_{idx:03}.npz",time=times,coeff=states,
                        fields=net.names,modes=b.modes,**spatial)

