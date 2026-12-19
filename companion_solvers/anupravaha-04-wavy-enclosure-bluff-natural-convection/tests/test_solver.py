import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import solve_differentially_heated_cavity

def test_de_vahl_davis_and_dalal_nusselt_scaling():
    r3 = solve_differentially_heated_cavity(25, 1e3, 0.71, 700)
    r4 = solve_differentially_heated_cavity(25, 1e4, 0.71, 1100)
    # De Vahl Davis (1983) exact benchmarks: Nu(1e3)=1.118, Nu(1e4)=2.243
    assert 1.05 <= r3["nu_hot"] <= 1.22
    assert 1.95 <= r4["nu_hot"] <= 2.45
    assert r4["psi_max"] > 3.0 * r3["psi_max"]
