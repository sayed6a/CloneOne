"""Transparent host/compartment comparison for protein construct selection."""
from copy import deepcopy
import re
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from cloneone.services.protein_profiling import profile_protein_expression, _window_hydropathy
from cloneone.services.analysis_identity import fingerprint, sequence_sha256

HOST_CONTEXTS=(
    ('E. coli cytoplasm','cytosolic','bacterial'),
    ('E. coli periplasm','periplasmic','bacterial'),
    ('Bacillus secretion','extracellular','bacterial'),
    ('S. cerevisiae','secretory/cytosolic','yeast'),
    ('Komagataella/Pichia','secretory/cytosolic','yeast'),
    ('Sf9/Sf21','secretory/cytosolic/membrane','insect'),
    ('High Five','secretory/cytosolic/membrane','insect'),
    ('HEK293/HEK293T','secretory/cytosolic/membrane','mammalian'),
    ('CHO','secretory/cytosolic/membrane','mammalian'),
)
EXPRESSION_GOALS=('Soluble cytosolic protein','Periplasmic protein','Extracellular secretion',
                  'Membrane protein','Native-like processing / localization')


def region_rows(profile):
    seq=profile['sequence'];features=profile['features'];rows=[]
    def add(label,a,b,note,evidence='Sequence screen'):
        rows.append({'Feature':label,'Start (aa, 1-based)':a,'End (aa, inclusive)':b,
                     'Region':'N-terminal' if a==1 else 'C-terminal' if b==len(seq) else 'N-terminal region' if a<=35 else 'Internal',
                     'Sequence':seq[a-1:b],'Evidence':evidence,'Interpretation':note,
                     'start':a-1,'end':b})
    signal=features.get('signal_peptide_candidate')
    if signal: add(signal['type'],1,signal['end'],'Export signal versus membrane anchor is unresolved; no cleavage site inferred.')
    for hit in features['tm_candidates']:
        add('Hydrophobic / TM candidate',hit['start'],hit['end'],
            'Overlaps N-terminal signal/anchor candidate; retained as ambiguous topology.' if hit['overlaps_signal_candidate'] else 'Hydropathy screen for alpha-helical membrane segments; not a topology model.')
    for hit in features['terminal_motifs']+features['functional_motif_candidates']:
        add(hit['name'],hit['start'],hit['end'],hit['interpretation'])
    for hit in features['low_complexity_regions']:
        add('Low complexity',hit['start'],hit['end'],'Composition screen; does not establish disorder or poor expression.')
    for position in features['n_glycosylation_sequons']:
        add('N-X-S/T sequon',position,position+2,'Candidate sequon in any source protein; occupancy requires appropriate secretory topology and host machinery.')
    # Broad basic clusters are shown as weak candidates, never a localization assignment.
    for match in re.finditer(r'(?=([KR]{4,}))',seq):
        if match.start() and seq[match.start()-1] in 'KR': continue
        add('Basic cluster / NLS-like candidate',match.start()+1,match.start()+len(match[1]),
            'Short basic sequence; nuclear import requires context/partner evidence and a suitable eukaryotic host.')
    return rows


def analyze_expression_hosts(sequence, *, domain, origin, host, goal=EXPRESSION_GOALS[0],
                             require_native_glycosylation=False, evidence=None):
    if goal not in EXPRESSION_GOALS: raise ValueError('Unknown expression objective.')
    profile=profile_protein_expression(sequence,domain=domain,origin=origin,host=host)
    seq=profile['sequence'];f=profile['features'];regions=region_rows(profile)
    imported=[]
    for package in evidence or []:
        if package.get('sequence_sha256')!=sequence_sha256(seq): raise ValueError('Protein evidence is for another sequence.')
        if package.get('run_status')=='completed': imported.extend(package.get('hits',[]))
    for hit in imported:
        a,b=hit['start'],hit['end']
        regions.append({'Feature':hit['label'],'Start (aa, 1-based)':a+1,'End (aa, inclusive)':b,
                        'Region':'N-terminal' if a==0 else 'C-terminal' if b==len(seq) else 'Internal',
                        'Sequence':seq[a:b],'Evidence':f"Imported {hit['method']} {hit['method_version']}",
                        'Interpretation':hit.get('interpretation','Imported model/annotation; preserve its scope and confidence.'),'start':a,'end':b})
    model_tm=[h for h in imported if h['type'].casefold() in {'transmembrane','tm','membrane'}]
    model_signal=[h for h in imported if h['type'].casefold() in {'signal_peptide','signal peptide'}]
    tm=len(model_tm) if model_tm else len(f['tm_candidates'])
    signal=bool(model_signal or f['signal_peptide_candidate'])
    signalp_negative=any(p.get('method')=='SignalP' and p.get('run_status')=='completed'
        and p.get('settings',{}).get('prediction')=='OTHER' for p in evidence or [])
    if signalp_negative and not model_signal: signal=False
    localization=[]
    if signalp_negative:
        localization.append({'Candidate':'SignalP reports no signal peptide','Evidence':'Imported SignalP result',
            'Reason':'Model result within its stated organism mode. Limited sequence-screen candidates remain visible for comparison; signal absence does not determine cellular localization.'})
    if tm: localization.append({'Candidate':'Membrane-associated','Evidence':'Imported topology' if model_tm else 'Hydrophobic screen',
                                'Reason':'Hydrophobic segments detected; N-terminal signal versus anchor remains ambiguous without joint topology evidence.'})
    if signal: localization.append({'Candidate':'Periplasmic / secretory pathway / extracellular','Evidence':'Imported signal prediction' if model_signal else 'N-terminal sequence screen',
                                    'Reason':'Host-specific targeting and cleavage must be established; a signal does not prove extracellular release.'})
    for hit in f['terminal_motifs']:
        localization.append({'Candidate':hit['name'],'Evidence':'Terminal motif candidate','Reason':hit['interpretation']})
    if not localization: localization.append({'Candidate':'Cytosolic candidate; localization unresolved','Evidence':'Absence of detected targeting features',
                                              'Reason':'Absence in this limited screen is not proof of cytosolic localization.'})
    comparisons=[]
    for name,compartment,system in HOST_CONTEXTS:
        concerns=[];support=[];priority=2;rules=[]
        if name=='E. coli cytoplasm':
            priority=0 if goal==EXPRESSION_GOALS[0] and not tm and not require_native_glycosylation else 3
            support.append('Accessible initial screen for an unmodified soluble product.')
            if signal: concerns.append('Native export sequence may need a deliberate construct change; do not remove it without a mature-product boundary.')
            if f['cysteine_count']>=4: concerns.append('Cysteines warrant checking disulfide dependence; reducing cytoplasm may be unsuitable if disulfides are required.')
            rules.append('EC_CYTOSOL')
        if name=='E. coli periplasm':
            priority=0 if goal=='Periplasmic protein' else 2
            support.append('Oxidizing periplasm can support disulfide formation with a compatible export pathway.')
            concerns.append('Periplasmic localization requires a validated host signal and does not imply extracellular secretion.')
            rules.append('EC_PERIPLASM')
        if name=='Bacillus secretion':
            priority=0 if goal=='Extracellular secretion' and domain=='prokaryotic' else 2
            concerns.append('Validate Bacillus-compatible secretion signal, proteolysis and product boundaries.')
        if system in {'yeast','insect','mammalian'}:
            support.append('Secretory pathway supports oxidative folding when a compatible signal routes the product there.')
            if goal in {'Extracellular secretion','Native-like processing / localization'}: priority=1
            if system=='mammalian' and (origin=='Mammalian' or require_native_glycosylation) and goal!=EXPRESSION_GOALS[0]: priority=0
            if system!='mammalian' and require_native_glycosylation:
                concerns.append('Glycan structures can differ from mammalian products; native-like glycosylation needs direct assessment.');priority+=2
            if system=='yeast': concerns.append('Check host-specific processing, glycosylation and proteolysis.')
        if require_native_glycosylation and system=='bacterial':
            concerns.append('Standard bacterial hosts do not supply native mammalian secretory glycosylation.');priority=4
        if tm and goal!='Membrane protein':
            concerns.append('Full-length soluble expression is uncertain with TM/anchor candidates; validate a domain construct or membrane-compatible workflow.')
            priority+=2
        if goal=='Membrane protein':
            priority=0 if (domain=='eukaryotic' and system in {'insect','mammalian'}) or (domain=='prokaryotic' and name=='E. coli cytoplasm') else 2
            concerns.append('Membrane insertion, extraction and stabilization require a membrane-protein workflow; soluble yield is not predicted.')
        if goal=='Periplasmic protein' and name!='E. coli periplasm':
            priority+=3;concerns.append('This host context does not provide the requested E. coli periplasmic compartment.')
        comparisons.append({'Host':name,'Compartment':compartment,'Assessment':'Priority for an initial screen' if priority<=1 else 'Conditional; review construct requirements',
                            'Supporting reasons':' '.join(support),'Constraints':' '.join(concerns),
                            'priority':priority,'rule_ids':rules or ['HOST_PROCESSING_CONTEXT']})
    comparisons.sort(key=lambda h:(h['priority'],list(x[0] for x in HOST_CONTEXTS).index(h['Host'])))
    lowest=comparisons[0]['priority']
    analysis=ProteinAnalysis(seq)
    profile.update(regions=regions,host_comparison=comparisons,
                   suggested_hosts=[h['Host'] for h in comparisons if h['priority']==lowest],
                   localization_candidates=localization,goal=goal,
                   folding_assessment={'status':'sequence_risk_screen','gravy':analysis.gravy(),
                     'instability_index':analysis.instability_index(),'cysteines':f['cysteine_count'],
                     'low_complexity_regions':len(f['low_complexity_regions']),
                     'interpretation':'Hydrophobicity, charge, cysteines and composition help identify construct risks. They do not establish a 3D fold, disulfide topology, aggregation kinetics or soluble yield.',
                     'tertiary_structure_status':'imported evidence available' if any(h['type'].casefold()=='structure' for h in imported) else 'not_run'},
                   hydropathy=[{'Residue':(a+b)//2,'Mean hydropathy':score} for a,b,score in _window_hydropathy(seq)],
                   imported_evidence=deepcopy(evidence or []),
                   model_run_summary=[{'Method':p['method'],'Version':p['method_version'],
                     'Status':p['run_status'],'Reported regions':len(p.get('hits',[])),
                     'Reported prediction':p.get('settings',{}).get('prediction','Region evidence; see imported results')}
                     for p in evidence or []],
                   analysis_fingerprint=fingerprint(seq,domain,origin,host,goal,require_native_glycosylation,evidence or []))
    return profile
