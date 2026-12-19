import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import simulate_supercritical_channel_regimes

def test_supercritical_enhancement_then_deterioration():
    rows = simulate_supercritical_channel_regimes()
    hs = [r["h_W_m2K"] for r in rows]
    # Heat transfer coefficient peaks near pseudo-critical enhancement then drops under HTD
    assert max(hs) > hs[0]
    assert hs[-1] < max(hs)
