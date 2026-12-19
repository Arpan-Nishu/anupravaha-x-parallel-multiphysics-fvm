import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import simulate_mfc_bioanode_channel

def test_mfc_current_vs_residence_time_tradeoff():
    rows = simulate_mfc_bioanode_channel()
    # Faster flow replenishes boundary layer (higher avg current density) while residence time lowers % single-pass COD conversion
    assert rows[-1]["avg_current_density_A_m2"] > rows[0]["avg_current_density_A_m2"]
    assert rows[0]["cod_removal_pct"] > rows[-1]["cod_removal_pct"] > 0.0
