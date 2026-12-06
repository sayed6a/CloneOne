"""Transparent host/compartment comparison for protein construct selection."""

from copy import deepcopy

from Bio.SeqUtils.ProtParam import ProteinAnalysis

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.analysis_identity import fingerprint, sequence_sha256
from cloneone.services.method_sources import MethodProvenance
from cloneone.services.protein_profiling import (
    _window_hydropathy,
    basic_cluster_regions,
    profile_protein_expression,
)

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
    for a,b in basic_cluster_regions(seq):
        add('Basic cluster / NLS-like candidate',a+1,b,
            'Basic sequence-composition candidate; nuclear import requires biological context and a compatible host.')
    return rows


def analyze_expression_hosts(sequence, *, domain, origin, host, goal=EXPRESSION_GOALS[0],
                             require_native_glycosylation=False, evidence=None, recipient=None):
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
    if recipient:
        if recipient.get('status') != 'resolved':
            raise ValueError('Validate the recipient host before interpreting its expression context.')
        profile['recipient']=deepcopy(recipient)
        profile['recipient_analysis']=recipient_context_analysis(profile,recipient,origin,goal,require_native_glycosylation)
    return profile


def recipient_context_analysis(profile, recipient, origin, goal, require_glycosylation=False):
    """Concrete sequence findings drive recipient-specific review actions."""
    f=profile['features']; seq=profile['sequence']; rows=[]
    def add(rule, finding, action, basis='Sequence and host-context screen'):
        rows.append({'Rule':rule,'Finding':finding,'Action':action,'Evidence':basis})
    group=recipient['group']; system=recipient['system']; name=recipient['name']
    signal=f.get('signal_peptide_candidate'); tm=f['tm_candidates']
    if signal:
        add('EXISTING_SIGNAL',f"Existing N-terminal signal/anchor candidate: residues 1–{signal['end']} ({signal['sequence']}).",
            'Confirm cleavage and topology before choosing a mature-domain boundary. Cross-host recognition must be checked; do not append a second leader automatically.')
    if tm:
        add('TM_PRODUCT',f'{len(tm)} hydrophobic segment candidate(s) in the actual sequence.',
            'For a membrane product, evaluate a membrane-compatible host and extraction workflow. For soluble expression, select boundaries supported by domain/topology evidence; do not delete hydrophobic stretches automatically.')
    if system=='eukaryotic' and origin in {'Bacterial','Bacteriophage','Archaeal','Other prokaryotic virus','Bacterium','Cyanophage'}:
        add('PROK_TO_EUK','Protein source context is prokaryotic/viral and the recipient is eukaryotic.',
            'Assess the existing leader in the recipient context. A bacterial signal is neither assumed functional nor assumed nonfunctional in this recipient.')
    if system=='prokaryotic' and origin in {'Mammalian','Mammal','Yeast','Fungus','Filamentous fungus','Plant','Alga','Insect','Eukaryotic virus'}:
        add('EUK_TO_PROK','Protein source context is eukaryotic and the recipient is prokaryotic.',
            'Use a spliced CDS. Assess required disulfides, glycosylation, cofactors and native processing before synonymous optimization.')
    if group=='Yeast':
        add('YEAST_PROCESSING','Yeast recipient selected.',
            'For an alpha-factor fusion, verify vector-derived Kex2 junction and possible residual Ste13-processed residues against the intended mature N terminus. A short KR motif alone does not identify a complete alpha-factor leader.',
            'Thermo Fisher EasySelect/Pichia processing manual')
    elif group=='Insect':
        add('INSECT_CONTEXT','Insect-cell recipient selected.',
            'Check the actual baculovirus or nonviral vector, secretion leader and glycan requirements. Insect glycosylation is not assumed equivalent to mammalian processing.')
    elif group=='Mammal':
        add('MAMMAL_CONTEXT','Mammalian-cell recipient selected.',
            'Verify transcript initiation context, secretory signal, processing and cell-line-specific requirements; tissue/organoid identity is not a yield predictor.')
    elif group=='Alga':
        add('ALGA_COMPARTMENT','Algal recipient selected.',
            'Resolve nuclear versus chloroplast expression, genetic code and regulatory context. Transit peptides and nuclear introns require construct-specific evidence; do not reuse yeast leaders by default.')
    elif group=='Fish':
        add('FISH_CONTEXT','Zebrafish/fish recipient selected.',
            'Specify tissue/cell type, delivery and subcellular product. A vertebrate context alone does not validate a production-cell optimization profile.')
    elif group=='Archaeon':
        add('ARCHAEA_CONTEXT','Archaeal recipient selected.',
            'Inspect leaderless versus leadered initiation and host-specific folding/salt/temperature requirements. Do not substitute bacterial RBS or secretion assumptions.')
    elif group=='Bacterium':
        add('BACTERIAL_CONTEXT','Bacterial recipient selected.',
            'Match the actual promoter/polymerase, initiation region and export machinery. A generic bacterial profile does not establish strain-specific expression.')
        if 'Rosetta' in name:
            add('ROSETTA_TRNA','Supplemental-tRNA host selected.',
                'The bundled BL21 codon preset does not model supplemental tRNA expression; sequence changes remain transparent heuristic choices.')
        if 'Origami' in name:
            add('OXIDIZING_CYTOPLASM','Oxidizing-cytoplasm host context selected.',
                'Consider disulfide-dependent products, but verify folding and activity rather than treating cysteine count as proof of disulfide topology.')
    else:
        add('OTHER_EUK_CONTEXT','A custom eukaryotic recipient outside the supported host families is selected.',
            'Confirm species, cellular compartment, transcript processing and leader compatibility using organism-specific evidence. No bacterial initiation or secretion assumptions are applied.')
    if f['n_glycosylation_sequons']:
        add('GLYCOSYLATION_CONTEXT',f"{len(f['n_glycosylation_sequons'])} N-X-S/T sequon(s) detected independently of the source label.",
            'Occupancy requires suitable exposure and host machinery. Determine whether these sites are functionally required; synonymous codon changes retain them.')
    if require_glycosylation and system=='prokaryotic':
        add('GLYCOSYLATION_MISMATCH','Native-like mammalian glycosylation is requested in a standard prokaryotic recipient.',
            'This requirement is not met by the default host context; choose an appropriate eukaryotic system or supply evidence for a specifically engineered glycosylation system.')
    if tm:
        add('EXTRACTION_MEMBRANE','Membrane/anchor candidates can complicate extraction from soluble lysate.',
            'Compare a validated soluble domain with the full-length membrane product; detergent/lipid compatibility requires experimental screening.')
    else:
        add('EXTRACTION_SOLUBLE','No alpha-helical membrane candidate was flagged in the limited screen.',
            'Soluble-lysate recovery is still unconfirmed. Measure soluble fraction and activity; this screen cannot exclude beta-barrels or aggregation.')
    add('SOLUBILITY_TAGS','Fusion tags are construct options, not a predicted rescue.',
        'Evaluate MBP or SUMO for difficult soluble products with a verified sequence and cleavage site. His tags mainly support purification. Check whether the product remains soluble after tag removal.',
        'MBP fusion studies; sequence/cleavage-context review')
    return rows


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "Expression hosts and compartments were compared against the "
                "construct, and the comparison reported."
            ),
            method=(
                "A sequence screen read against a table of host and "
                "compartment properties, with the reasoning shown per row"
            ),
            limitations=(
                "This is a structured comparison to help a choice, not a "
                "prediction of expression, yield or solubility in any host. "
                "No host ranking here has been validated experimentally, and "
                "the table does not know the strain, the vector, the induction "
                "conditions or the protein's own biology."
            ),
        ),
    ),
)
