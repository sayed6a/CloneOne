"""Bounded local ViennaRNA calculations in a disposable worker process."""
import json
import subprocess
import sys

from cloneone.services.analysis_identity import sequence_sha256

MAX_FOLD_NT=1500
WORKER = r'''
import json, sys
try:
    import resource
    resource.setrlimit(resource.RLIMIT_AS, (1024*1024*1024, 1024*1024*1024))
    resource.setrlimit(resource.RLIMIT_CPU, (30, 30))
except (ImportError, ValueError, OSError):
    pass
request=json.load(sys.stdin)
try:
    import RNA
except ImportError:
    print(json.dumps({'status':'unavailable','reason':'Install the optional ViennaRNA Python package locally.'})); sys.exit(0)
try:
    md=RNA.md();md.temperature=request['temperature_c'];md.dangles=2;md.noLP=int(request['no_lonely_pairs'])
    fold=RNA.fold_compound(request['sequence'],md)
    structure,mfe=fold.mfe()
    fold.exp_params_rescale(mfe)
    _,ensemble=fold.pf();centroid,distance=fold.centroid()
    print(json.dumps({'status':'completed','version':getattr(RNA,'__version__','unknown'),
        'structure':structure,'mfe_kcal_mol':mfe,'ensemble_kcal_mol':ensemble,
        'centroid':centroid,'centroid_distance':distance}))
except Exception as exc:
    print(json.dumps({'status':'failed','reason':str(exc)}))
'''


def fold_rna(sequence, *, temperature_c=37.0, no_lonely_pairs=False, timeout_s=20, scope='supplied RNA'):
    sequence=''.join(sequence.split()).upper().replace('T','U')
    result={'status':'not_run','method':'ViennaRNA','sequence_sha256':sequence_sha256(sequence),
            'scope':scope,'settings':{'temperature_c':float(temperature_c),'no_lonely_pairs':bool(no_lonely_pairs),
            'dangles':2,'energy_parameters':'installed ViennaRNA default RNA model','salt':'installed model default',
            'timeout_s':min(30,max(1,float(timeout_s))),'max_length_nt':MAX_FOLD_NT},
            'limitations':'Secondary-structure ensemble without pseudoknots, modifications, protein partners or experimental expression validation.'}
    if not sequence or set(sequence)-set('ACGU'):
        return dict(result,status='failed',reason='Folding requires unambiguous A/C/G/U.')
    if not 0<=temperature_c<=100: return dict(result,status='failed',reason='Temperature must be 0–100 °C.')
    if len(sequence)>MAX_FOLD_NT:
        return dict(result,reason=f'Select an explicit window of at most {MAX_FOLD_NT} nt; no silent whole-sequence approximation.')
    request={'sequence':sequence,'temperature_c':temperature_c,'no_lonely_pairs':no_lonely_pairs}
    try:
        run=subprocess.run([sys.executable,'-X','utf8','-c',WORKER],input=json.dumps(request),capture_output=True,text=True,encoding='utf-8',timeout=result['settings']['timeout_s'])
        if run.returncode: return dict(result,status='failed',reason='Folding worker exited or exceeded its resource limit.')
        return dict(result,**json.loads(run.stdout))
    except subprocess.TimeoutExpired: return dict(result,status='timed_out',reason='Folding exceeded the configured wall-time limit.')
    except (OSError,ValueError) as exc: return dict(result,status='failed',reason=str(exc))
