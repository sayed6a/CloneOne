def _remap_interval(start,end,replace_start,replace_end,new_len):
    start=int(start);end=int(end);replace_start=int(replace_start);replace_end=int(replace_end)
    delta=int(new_len)-(replace_end-replace_start)
    if end<=replace_start:return start,end
    if start>=replace_end:return start+delta,end+delta
    if start>=replace_start and end<=replace_end:return None
    if start<replace_start and end>replace_end:return start,end+delta
    if start<replace_start<end<=replace_end:
        return (start,replace_start) if replace_start>start else None
    if replace_start<=start<replace_end<end:
        ns=replace_start+int(new_len);ne=end+delta
        return (ns,ne) if ne>ns else None
    return None


def remap_features_for_replacement(features,replace_start,replace_end,new_len):
    """Remap feature coordinates after a sequence replacement.

    Imported GenBank/SnapGene features carry ``parts`` even when they are simple
    locations. Remapping those parts keeps the Construct Review map synchronized
    after saved insertions, deletions and substitutions.
    """
    out=[]
    for f in features or []:
        nf=dict(f)
        raw_parts=f.get("parts")
        if raw_parts:
            mapped=[]
            for part in raw_parts:
                r=_remap_interval(part.get("start",0),part.get("end",0),replace_start,replace_end,new_len)
                if not r:continue
                np=dict(part);np["start"],np["end"]=r;mapped.append(np)
            if not mapped:continue
            nf["parts"]=mapped
            nf["start"]=min(x["start"] for x in mapped)
            nf["end"]=max(x["end"] for x in mapped)
            out.append(nf)
            continue
        r=_remap_interval(f.get("start",0),f.get("end",0),replace_start,replace_end,new_len)
        if not r:continue
        nf["start"],nf["end"]=r;out.append(nf)
    return out
