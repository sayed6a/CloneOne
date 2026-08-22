from dataclasses import dataclass
from sequence_utils import gc_percent,reverse_complement
try:
    import primer3
except Exception:
    primer3=None

@dataclass
class PrimerMetrics:
    total_length:int
    annealing_length:int
    tm:float
    gc_ann:float
    gc_total:float
    overlap_tm:float|None=None

def calc_tm(seq):
    if not seq:return 0.0
    if primer3:
        try:return float(primer3.calc_tm(seq))
        except Exception:pass
    return 2*(seq.count("A")+seq.count("T"))+4*(seq.count("G")+seq.count("C"))

def build_cloning_primer(ann,site="",leader="",frame_bases=""):
    return (leader+site+frame_bases+ann).upper()

def primer_metrics(full,ann,overlap=""):
    return PrimerMetrics(len(full),len(ann),calc_tm(ann),gc_percent(ann),gc_percent(full),calc_tm(overlap) if overlap else None)

def default_annealing_primers(template,n=20):
    return template[:n],reverse_complement(template[-n:])
