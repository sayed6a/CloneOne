"""Benchmark harness fails closed for missing, unpinned or changed data."""
import hashlib
import importlib.util
import io
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord


def test_reference_runner_requires_pinned_bytes_and_checks_reference_translation(tmp_path):
    spec=importlib.util.spec_from_file_location('reference_benchmark',Path(__file__).parents[1]/'benchmarks/run_reference_benchmark.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    record=SeqRecord(Seq('ATGAAATAA'),id='SYNTHETIC.1',description='Synthetic software control')
    record.annotations={'molecule_type':'mRNA','taxonomy':['Eukaryota']}
    record.features=[SeqFeature(SimpleLocation(0,9,strand=1),type='CDS',qualifiers={'translation':['MK']})]
    stream=io.StringIO();SeqIO.write(record,stream,'genbank');raw=stream.getvalue().encode()
    case={'filename':'synthetic.gb','accession':'SYNTHETIC.1','scope':'cds',
          'source_url':'synthetic control','file_sha256':hashlib.sha256(raw).hexdigest()}
    assert module.evaluate_record(case,tmp_path)['status']=='NOT_RUN'
    path=tmp_path/'synthetic.gb';path.write_bytes(raw)
    assert module.evaluate_record(case,tmp_path)['status']=='PASS'
    path.write_bytes(raw.replace(b'ATG',b'ATC')+b'\n')
    assert module.evaluate_record(case,tmp_path)['status']=='FAIL'
