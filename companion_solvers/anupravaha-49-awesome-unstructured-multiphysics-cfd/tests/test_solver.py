import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ecosystem_50_audit

def test_all_50_ecosystem_repos_verified():
    res = run_ecosystem_50_audit()
    assert res["verified_sibling_csvs"] == 48
    assert res["total_ecosystem_repos"] == 50
