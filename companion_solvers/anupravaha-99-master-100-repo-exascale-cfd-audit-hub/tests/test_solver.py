import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_master_100_audit

def test_all_100_repositories_verified():
    res = run_master_100_audit()
    assert res["verified_sibling_csvs"] == 98
    assert res["total_verified_git_repos"] == 100
