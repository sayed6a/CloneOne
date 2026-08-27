from cloneone.support_feedback import (
    developer_bug_directory,
    load_comments,
    save_bug_report,
    save_comment,
    save_support_request,
)
from project_repository import list_projects


def test_comments_support_requests_and_bugs_are_stored_separately(tmp_path):
    save_comment(tmp_path,title="Question",message="How does this work?",rating=5)
    support=save_support_request(tmp_path,subject="Help",message="Please help")
    bug=save_bug_report(
        tmp_path,
        summary="Crash on import",
        description="The app stopped.",
        steps="Open importer",
        window="Construct Annotation Tool",
    )
    comments=load_comments(tmp_path)
    assert len(comments)==1
    assert "How does this work?" in comments[0]["text"]
    assert support.parent.name=="support_requests"
    assert bug.parent==developer_bug_directory(tmp_path)
    assert bug.parent.name=="Bugs reported by users"
    assert list_projects(tmp_path)==[]
