"""Translate only schema-owned keys in v0.2 configs; species and chemical IDs remain opaque."""
import json
from pathlib import Path


def normalize(doc,new):
    old=json.loads((Path(__file__).parent/"resources/legacy_fields.json").read_text(encoding="utf-8"))
    if not any(group in doc for group in old["groups"]):
        return doc
    old_records=old["records"]
    aliases={label:key for label,(key,_) in old_records["Популяция"].items() if key in ("k","rho","eta","affinity")}
    def record(obj,src,dst):
        if not isinstance(obj,dict):
            return obj
        by_key={key:label for label,(key,_) in dst.items()}
        result={}
        for label,box in obj.items():
            if label not in src or not isinstance(box,dict):
                result[label]=box
                continue
            key,kind=src[label]
            box={ {"значение":"value","пояснение":"description"}.get(k,k):v for k,v in box.items()}
            v=box.get("value")
            def nested(row,old_name,new_name):
                return record(row,old_records[old_name],new["records"][new_name])
            if kind=="chems" and isinstance(v,dict):
                v={n:nested(r,"Вещество","Chemical") for n,r in v.items()}
            elif kind=="pops" and isinstance(v,list):
                v=[nested(r,"Популяция","Population") for r in v]
            elif kind=="profile" and isinstance(v,dict):
                v=nested(v,"Профиль","Profile")
            elif kind in ("bounds","noise") and isinstance(v,dict):
                v={aliases.get(n,n):r for n,r in v.items()}
            elif kind=="drift" and isinstance(v,dict):
                v={typ:{aliases.get(n,n):r for n,r in vals.items()} if isinstance(vals,dict) else vals for typ,vals in v.items()}
            if "value" in box:
                box["value"]=v
            result[by_key[key]]=box
        return result
    groups={next(iter(v.values()))[0]:(n,v) for n,v in new["groups"].items()}
    result={}
    for label,value in doc.items():
        if label=="Инструкция":
            result["Instructions"]=value
        elif label in old["groups"]:
            src=old["groups"][label]
            name,dst=groups[next(iter(src.values()))[0]]
            result[name]=record(value,src,dst)
        else:
            result[label]=value
    return result
