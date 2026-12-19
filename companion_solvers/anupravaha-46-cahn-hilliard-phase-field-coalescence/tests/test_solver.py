import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_cahn_hilliard_coalescence

def test_energy_dissipation_and_droplet_coalescence():
    res = run_cahn_hilliard_coalescence()
    assert res["monotone_violations"] == 0
    assert res["energy_final"] < 0.80 * res["energy_initial"]
    assert res["bridge_center_phi"] > 0.85  # Coalesced neck filled with droplet phase (+1)
    assert res["mass_conservation_err"] < 1e-14
