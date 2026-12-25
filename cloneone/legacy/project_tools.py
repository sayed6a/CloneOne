from __future__ import annotations

import json
from io import BytesIO
from zipfile import ZIP_DEFLATED, ZipFile

from cloneone import __version__
from cloneone.legacy.report_tools import build_cloneone_pdf, clone_results_csv


def make_project_json(project_name, reference_length, insert_start, insert_end,
                      clone_results, settings, ab1_summary=None):
    summary=[]
    for r in clone_results or []:
        summary.append({
            "Clone":r["Clone"],
            "Reads":r["Reads"],
            "Mean identity %":round(r["Mean identity %"],4),
            "Insert coverage %":round(r["Insert coverage %"],4),
            "5' junction coverage %":round(r["5' junction coverage %"],4),
            "3' junction coverage %":round(r["3' junction coverage %"],4),
            "Confirmed changes":r["Confirmed changes"],
            "Conflicts":r["Conflicts"],
            "Result":r["Result"],
        })
    return {
        "tool":"CloneOne",
        "version":__version__,
        "project":project_name or "Untitled",
        "reference_length":reference_length,
        "insert_start_1based":insert_start+1,
        "insert_end_1based":insert_end,
        "verification_settings":settings or {},
        "clone_results":summary,
        "ab1_summary":ab1_summary or [],
    }

def build_project_package(project_name, reference_seq, insert_start, insert_end,
                          clone_results, settings, notes="", ab1_summary=None):
    project=make_project_json(
        project_name,len(reference_seq),insert_start,insert_end,
        clone_results,settings,ab1_summary
    )
    pdf=build_cloneone_pdf(
        project_name=project_name,
        reference_name="Expected construct",
        reference_length=len(reference_seq),
        insert_start=insert_start,
        insert_end=insert_end,
        clone_results=clone_results or [],
        notes=notes,
    )
    csv_text=clone_results_csv(clone_results or [])
    fasta=f">expected_construct_v{__version__.replace('.', '_')}\n{reference_seq}\n"

    buf=BytesIO()
    with ZipFile(buf,"w",ZIP_DEFLATED) as z:
        z.writestr("CloneOne_project.json",json.dumps(project,indent=2))
        z.writestr("CloneOne_verification_report.pdf",pdf)
        z.writestr("CloneOne_clone_summary.csv",csv_text)
        z.writestr("CloneOne_expected_construct.fasta",fasta)
        z.writestr("README.txt",
                   f"CloneOne {__version__} automatic project package.\n"
                   "Contains project metadata, expected construct, verification summary, and PDF report.\n")
    return buf.getvalue(), project
