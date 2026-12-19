import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import simulate_vrfb_polarization_and_species_depletion

def test_vrfb_monotonic_polarization_and_efficiency():
    rows = simulate_vrfb_polarization_and_species_depletion()
    volts = [r["V_cell_V"] for r in rows]
    assert all(volts[i] > volts[i + 1] for i in range(len(volts) - 1))
    assert 1.30 <= rows[0]["E_ocv_V"] <= 1.45
    assert rows[-1]["power_density_W_m2"] > 1500.0
