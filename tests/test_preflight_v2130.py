from cloneone.preflight import environment_report, format_environment_report, python_gate


def test_python_gate_has_core_fields():
    report = python_gate()
    assert 'version' in report
    assert 'supported' in report
    assert report['supported_range'] == '>=3.11,<3.14'


def test_environment_report_shape():
    report = environment_report()
    assert 'runtime' in report
    assert 'packages' in report
    assert 'summary' in report
    assert 'pip_check' in report
    rendered = format_environment_report(report)
    assert 'CloneOne Environment Verification' in rendered
