"""Reproducible Primer3 conditions and explicit full-oligo model limits.

Primer3 is reached through cloneone.services.primer3_runtime, because
CloneOne does not carry it: see cloneone/extras.py.
"""
from dataclasses import dataclass, asdict

from cloneone.services.primer3_runtime import primer3_module


@dataclass(frozen=True)
class ThermodynamicConditions:
    monovalent_mm: float = 50.0
    divalent_mm: float = 1.5
    dntp_mm: float = 0.6
    oligo_nm: float = 50.0
    temperature_c: float = 37.0

    def kwargs(self):
        if min(self.monovalent_mm,self.divalent_mm,self.dntp_mm)<0 or self.oligo_nm<=0:
            raise ValueError('Thermodynamic concentrations must be nonnegative; oligo concentration must be positive.')
        return {'mv_conc':self.monovalent_mm,'dv_conc':self.divalent_mm,
                'dntp_conc':self.dntp_mm,'dna_conc':self.oligo_nm}


DEFAULT_CONDITIONS=ThermodynamicConditions()


def calculate_tm(sequence,conditions=DEFAULT_CONDITIONS):
    return float(primer3_module().calc_tm(sequence,**conditions.kwargs()))


def full_oligo_structures(sequence,partner='',conditions=DEFAULT_CONDITIONS):
    for value in (sequence,partner):
        if set(value.upper())-set('ACGT'): raise ValueError('Oligo thermodynamics requires A/C/G/T only.')
    params={**conditions.kwargs(),'temp_c':conditions.temperature_c}
    def run(function,*values):
        if any(len(v)>60 for v in values):
            return {'status':'not_run','structure_found':False,'tm_c':None,'dg_cal_mol':None,
                    'reason':'Full-oligo structures limited to 60 nt in this adapter; no short-tail approximation substituted.'}
        result=function(*values,**params)
        return {'status':'completed','structure_found':bool(result.structure_found),'tm_c':round(float(result.tm),3),
                'dg_cal_mol':float(result.dg),'dh_cal_mol':float(result.dh),'ds_cal_mol_k':float(result.ds)}
    primer3=primer3_module()
    return {'hairpin':run(primer3.calc_hairpin,sequence),
            'homodimer':run(primer3.calc_homodimer,sequence),
            'heterodimer':run(primer3.calc_heterodimer,sequence,partner) if partner else None,
            'conditions':asdict(conditions),'method':'Primer3','version':primer3.__version__,
            'scope':'Full oligo structures; annealing-region Tm is reported separately for tailed primers.'}
