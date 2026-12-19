import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import simulate_1d_radial_battery_pcm

def test_hybrid_battery_pcm_clamping_hierarchy():
    res = simulate_1d_radial_battery_pcm(50, 360.0, 2.0)
    assert res["DryAir"]["peak_K"] > res["PurePCM"]["peak_K"] + 3.0
    assert res["PurePCM"]["peak_K"] > res["HybridPCMLiquid"]["peak_K"] + 1.5
