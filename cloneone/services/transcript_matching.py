"""Bounded exact-block exploration for the existing transcript/genome view."""
import json
import subprocess
import sys

WORKER=r'''
import json,sys
from difflib import SequenceMatcher
try:
 import resource
 resource.setrlimit(resource.RLIMIT_AS,(768*1024*1024,768*1024*1024))
 resource.setrlimit(resource.RLIMIT_CPU,(10,10))
except (ImportError,ValueError,OSError): pass
d=json.load(sys.stdin);g=d['genome'];t=d['transcript']
rc=g.translate(str.maketrans('ACGT','TGCA'))[::-1]
out=[]
for strand,seq in ((1,g),(-1,rc)):
 blocks=[(b.a,b.b,b.size) for b in SequenceMatcher(None,seq,t,autojunk=False).get_matching_blocks() if b.size>=d['minimum_block_nt']]
 out.append((sum(b[2] for b in blocks)/len(t),strand,blocks))
print(json.dumps(out))
'''


def exact_blocks(genome,transcript,minimum_block_nt=12,timeout_s=8):
    if minimum_block_nt<3: raise ValueError('Minimum exact block must be at least 3 nt.')
    try:
        result=subprocess.run([sys.executable,'-c',WORKER],input=json.dumps({'genome':genome,'transcript':transcript,'minimum_block_nt':minimum_block_nt}),
                              text=True,capture_output=True,timeout=min(20,max(1,timeout_s)))
        if result.returncode: raise ValueError('Transcript matching worker failed or exceeded its resource limit. Import splice-aware alignment/annotation evidence.')
        return json.loads(result.stdout)
    except subprocess.TimeoutExpired as exc:
        raise ValueError('Transcript matching timed out. Narrow the genomic locus or import a splice-aware alignment.') from exc
