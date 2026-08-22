def remap_features_for_replacement(features,replace_start,replace_end,new_len):
    delta=new_len-(replace_end-replace_start)
    out=[]
    for f in features or []:
        s=int(f["start"]);e=int(f["end"]);nf=dict(f)
        if e<=replace_start:
            out.append(nf);continue
        if s>=replace_end:
            nf["start"]=s+delta;nf["end"]=e+delta;out.append(nf);continue
        if s>=replace_start and e<=replace_end:
            continue
        if s<replace_start and e>replace_end:
            nf["end"]=e+delta;out.append(nf);continue
        if s<replace_start<e<=replace_end:
            nf["end"]=replace_start
            if nf["end"]>nf["start"]:out.append(nf)
            continue
        if replace_start<=s<replace_end<e:
            nf["start"]=replace_start+new_len;nf["end"]=e+delta
            if nf["end"]>nf["start"]:out.append(nf)
    return out
