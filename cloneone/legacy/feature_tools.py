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


def remap_features_for_replacement(features,replace_start,replace_end,new_len,*,review=False,ambiguous_span=None):
    """Remap feature coordinates after a sequence replacement.

    Imported GenBank/SnapGene features carry ``parts`` even when they are simple
    locations. Remapping those parts keeps the Construct Review map synchronized
    after saved insertions, deletions and substitutions.
    """
    if review:
        return _review_remap(features,replace_start,replace_end,new_len,ambiguous_span)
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


def _review_remap(features, start, end, new_len, ambiguous_span):
    """Keep uncertain annotations as review records, never plausible stale locations."""
    from copy import deepcopy

    from cloneone.services.feature_coordinates import remap_location_qualifiers
    delta=new_len-(end-start)
    output=[]
    for original in features or []:
        f=deepcopy(original)
        parts=f.get('parts') or [dict(start=f.get('start'),end=f.get('end'),strand=f.get('strand'))]
        changed=False; moved=False; mapped=[]; reason=''
        for p in parts:
            try:
                a,b=int(p['start']),int(p['end'])
            except (TypeError,ValueError,KeyError):
                reason='Missing or invalid source coordinates.';break
            if p.get('ref') or p.get('ref_db'):
                reason='Remote feature coordinates require their source record.';break
            if ambiguous_span and any(ambiguous_span[0] < boundary <= ambiguous_span[1] for boundary in (a,b)):
                reason='An indel in repeated DNA has multiple equally valid placements across this feature boundary.';break
            overlaps=(a < start < b) if start==end else (a<end and start<b)
            if overlaps and (start<=a or end>=b) and end-start!=new_len:
                reason='The edit removes or replaces a feature boundary; its new extent cannot be established.';break
            if end<=a:
                na,nb=a+delta,b+delta
            elif start>=b:
                na,nb=a,b
            elif end-start==new_len:
                na,nb=a,b
            else:
                na,nb=a,b+delta
            if nb<=na:
                reason='The feature was deleted by this edit.';break
            q=deepcopy(p);q.update(start=na,end=nb)
            if overlaps or (na,nb)!=(a,b):q.pop('location',None)
            mapped.append(q);changed|=overlaps;moved|=(na,nb)!=(a,b)
        if reason:
            f['review_status']='unmapped';f['review_note']=reason
            f.setdefault('review_original_location',deepcopy(parts))
            f.pop('start',None);f.pop('end',None);f.pop('parts',None);f.pop('location',None)
        else:
            f.update(start=min(p['start'] for p in mapped),end=max(p['end'] for p in mapped),parts=mapped)
            if moved or changed:
                f.pop('location',None)
                def position(i):
                    if i<start:return i
                    if i>=end:return i+delta
                    # Coordinates alone cannot preserve a recoding assertion
                    # when an edit changes the exceptional codon itself.
                    return None
                remap_location_qualifiers(f,position)
            if changed:
                f['review_status']='sequence_changed'
                f['review_note']='DNA within the annotation changed; verify its biological meaning and coding integrity.'
                qualifiers=f.setdefault('qualifiers',{})
                for key in ('translation','protein_id'):
                    if key in qualifiers:
                        qualifiers.setdefault('source_'+key,qualifiers.pop(key))
            else:
                f.setdefault('review_status','mapped')
        output.append(f)
    return output
