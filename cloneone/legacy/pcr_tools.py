from dataclasses import dataclass

from cloneone.legacy.sequence_utils import reverse_complement


@dataclass
class PCRResult:
    success:bool
    message:str
    product:str=""
    products:tuple=()
    forward_sites:int=0
    reverse_sites:int=0

def _all(h,n):
    out=[];p=0
    while True:
        i=h.find(n,p)
        if i<0:return out
        out.append(i);p=i+1

def simulate_pcr(template,fwd_ann,rev_ann,fwd_ext="",rev_ext="",circular=False):
    """Enumerate exact-match PCR products for one primer pair.

    Only perfect annealing matches are considered; mismatch tolerance, primer
    competition and efficiency are not modelled. On a circular template a product
    may cross the origin, so sites are searched across the junction and a product
    may not exceed the template length.

    A pair that can prime more than one distinct product does not get one silently
    chosen for it: every product is returned and ``success`` stays False so the
    caller reports the ambiguity.
    """
    template=str(template or "").upper()
    fwd_ann=str(fwd_ann or "").upper()
    rt=reverse_complement(str(rev_ann or "").upper())
    n=len(template)
    if not template or not fwd_ann or not rt:
        return PCRResult(False,"A template and both primers are required.")
    if max(len(fwd_ann),len(rt))>n:
        return PCRResult(False,"A primer is longer than the template.")
    # A site may start before the origin and continue past it, so scan the junction too.
    search=template+template[:max(len(fwd_ann),len(rt))-1] if circular else template
    forward=[f for f in _all(search,fwd_ann) if f<n]
    reverse=[r for r in _all(search,rt) if r<n]
    span=template+template if circular else template
    seen={};products=[]
    for f in forward:
        for r in reverse:
            end=r+len(rt)
            if circular and end<=f:  # The product runs forward through the origin.
                end+=n
            # Compare in unwrapped coordinates: the primer footprints must not overlap.
            if end-f>n or end-len(rt)<f+len(fwd_ann):
                continue
            product=span[f:end]
            if product and product not in seen:
                seen[product]=(f%n,end%n)
                products.append(product)
    if not products:
        return PCRResult(False,"Could not identify exact PCR product.",
                         forward_sites=len(forward),reverse_sites=len(reverse))
    products.sort(key=len)
    tails=lambda p:fwd_ext+p+reverse_complement(rev_ext)
    full=tuple(tails(p) for p in products)
    if len(products)>1:
        lengths=", ".join(f"{len(p):,} bp" for p in full)
        return PCRResult(False,
            f"These primers can prime {len(products)} distinct products ({lengths}); "
            f"{len(forward)} forward and {len(reverse)} reverse binding site(s) were found. "
            "Choose primers with single binding sites.",
            products=full,forward_sites=len(forward),reverse_sites=len(reverse))
    return PCRResult(True,"PCR product generated.",full[0],full,len(forward),len(reverse))
