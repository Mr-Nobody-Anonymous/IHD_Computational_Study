"""Tests for PCSK9 interface polarity decomposition, mutagenesis LOO, and cavity mapping."""

from __future__ import annotations

from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("Bio")
pcs = import_module("pcsk9_pocket_and_mutagenesis_deep_study")

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "structural_deep_study"


@pytest.fixture(scope="module")
def interface_3gcx() -> pd.DataFrame:
    cfg = next(c for c in pcs.COMPLEX_CONFIGS if c.pdb_id == "3GCX")
    return pcs.analyze_structure_interface(cfg, resids=pcs.KEY_RESIDS, n_points=100)


@pytest.fixture(scope="module")
def three_structure_benchmark() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    frames = [
        pcs.analyze_structure_interface(cfg, resids=pcs.KEY_RESIDS, n_points=100)
        for cfg in pcs.COMPLEX_CONFIGS
    ]
    per_struct = pd.concat(frames, ignore_index=True)
    summary = pcs.aggregate_interface_variability(per_struct)
    corr_df, residuals_df = pcs.evaluate_mutagenesis_models(summary, exp_path=pcs.EXP_FILE)
    return summary, corr_df, residuals_df


def test_cif_files_exist_and_resolutions_parse():
    expected_res = {
        "2P4E": (1.8, 2.2),
        "3BPS": (2.2, 2.6),
        "3GCX": (2.5, 2.9),
        "3P5C": (3.8, 4.5),
        "4NMX": (1.7, 2.1),
    }
    for cfg in pcs.ALL_STRUCTURE_CONFIGS:
        cif_path = pcs.STRUCT_DIR / cfg.cif_file
        assert cif_path.is_file(), f"Missing {cif_path}"
        res = pcs.read_cif_resolution(cif_path)
        assert res is not None
        lo, hi = expected_res[cfg.pdb_id]
        assert lo <= res <= hi, (cfg.pdb_id, res)


def test_sasa_decomposition_conservation_laws(interface_3gcx):
    df = interface_3gcx
    assert len(df) == len(pcs.KEY_RESIDS)
    assert (df["delta_total_sasa_A2"] >= 0.0).all()
    assert (df["delta_nonpolar_sasa_A2"] >= 0.0).all()
    assert (df["delta_polar_sasa_A2"] >= 0.0).all()

    tot_sum = df["delta_nonpolar_sasa_A2"] + df["delta_polar_sasa_A2"]
    assert np.allclose(tot_sum, df["delta_total_sasa_A2"], atol=0.05)

    sc_bb_sum = df["delta_sidechain_sasa_A2"] + df["delta_backbone_sasa_A2"]
    assert np.allclose(sc_bb_sum, df["delta_total_sasa_A2"], atol=0.05)
    assert (df["delta_removed_ala_sasa_A2"] <= df["delta_sidechain_sasa_A2"] + 0.05).all()


def test_r194_and_s153_mechanistic_signatures_in_3gcx(interface_3gcx):
    by_id = interface_3gcx.set_index("ResID")

    # R194: low nonpolar burial, conserved salt bridge + sidechain H-bonds to LDLR ASP310
    r194 = by_id.loc[194]
    assert r194["delta_nonpolar_sasa_A2"] < 5.0
    assert r194["salt_bridges_sidechain"] >= 1
    assert r194["hbonds_sidechain"] >= 1
    assert "ASP310" in str(r194["closest_partner_contact"])
    assert r194["min_polar_dist_A"] <= 3.1

    # S153: backbone-dominated burial; OG removed by S153A has ~0 burial and 0 H-bonds
    s153 = by_id.loc[153]
    assert s153["delta_backbone_sasa_A2"] > 40.0
    assert s153["delta_removed_ala_sasa_A2"] < 1.0
    assert s153["hbonds_all"] == 0
    assert s153["salt_bridges_sidechain"] == 0

    # F379: primary hydrophobic anchor + backbone H-bonds
    f379 = by_id.loc[379]
    assert f379["delta_nonpolar_sasa_A2"] > 35.0
    assert f379["hbonds_all"] >= 2

    # I369: pure hydrophobic packing
    i369 = by_id.loc[369]
    assert i369["delta_polar_sasa_A2"] == pytest.approx(0.0, abs=0.05)
    assert i369["delta_nonpolar_sasa_A2"] > 45.0


def test_leave_one_out_linear_exact_and_singleton_guard():
    X_exact = np.array([[1.0, 2.0], [2.0, 1.0], [3.0, 4.0], [4.0, 3.0], [5.0, 6.0]])
    y_exact = 1.5 + 2.0 * X_exact[:, 0] - 0.5 * X_exact[:, 1]
    res = pcs.leave_one_out_linear(X_exact, y_exact)
    assert res["loo_rmse"] == pytest.approx(0.0, abs=1e-10)
    assert res["loo_q2"] == pytest.approx(1.0, abs=1e-10)
    assert res["loo_pearson_r"] == pytest.approx(1.0, abs=1e-10)
    assert res["zero_var_folds"] == 0

    # Singleton indicator column (like R194A salt bridge): holding out index 3 leaves all zeros.
    X_sing = np.array(
        [[10.0, 0.0], [20.0, 0.0], [30.0, 0.0], [12.0, 2.0], [40.0, 0.0], [50.0, 0.0]]
    )
    y_sing = np.array([0.4, 0.8, 1.2, 2.5, 1.6, 2.0])
    res_sing = pcs.leave_one_out_linear(X_sing, y_sing)
    assert res_sing["zero_var_folds"] == 1
    assert np.isfinite(res_sing["loo_rmse"])


def test_kwon_benchmark_improves_over_total_sasa(three_structure_benchmark):
    _, corr_df, residuals_df = three_structure_benchmark
    assert len(residuals_df) == 8
    assert "D374Y" not in set(residuals_df["Mutation"])

    corr = corr_df.set_index("model_name")
    tot = corr.loc["Total SASA (baseline)"]
    sc_hb = corr.loc["Sidechain SASA + All H-bond"]
    np_hb = corr.loc["Nonpolar SASA + All H-bond"]
    sc_cnt = corr.loc["Sidechain contacts (<=4.5A)"]

    assert sc_hb["pearson_r"] > tot["pearson_r"]
    assert sc_hb["spearman_rho"] > tot["spearman_rho"]
    assert sc_hb["loo_q2"] > 0.5 > tot["loo_q2"]
    assert np_hb["loo_q2"] > 0.3 > tot["loo_q2"]
    assert sc_cnt["loo_q2"] > 0.5 > tot["loo_q2"]

    res_idx = residuals_df.set_index("Mutation")
    assert abs(res_idx.loc["S153A", "loo_err_total_sasa"]) > 1.0
    assert abs(res_idx.loc["R194A", "loo_err_total_sasa"]) > 1.0
    assert abs(res_idx.loc["S153A", "loo_err_sc_plus_hb_all"]) < 0.5
    assert abs(res_idx.loc["R194A", "loo_err_sc_plus_hb_all"]) < 0.5


def test_geometric_cavity_mapping_contrasts_domains_without_inventing_dg():
    cfg_2p4e = next(c for c in pcs.ALL_STRUCTURE_CONFIGS if c.pdb_id == "2P4E")
    cfg_4nmx = next(c for c in pcs.ALL_STRUCTURE_CONFIGS if c.pdb_id == "4NMX")

    pockets_2p4e, surf_2p4e = pcs.analyze_structure_cavities(cfg_2p4e, grid_spacing=1.0)
    pockets_4nmx, surf_4nmx = pcs.analyze_structure_cavities(cfg_4nmx, grid_spacing=1.0)

    assert not pockets_2p4e.empty
    assert "CHRD" in set(pockets_2p4e["domain_region"])
    chrd_top = pockets_2p4e[pockets_2p4e["domain_region"] == "CHRD"].iloc[0]
    assert chrd_top["volume_A3"] > 250.0
    assert chrd_top["max_depth_A"] > 10.0
    assert chrd_top["mean_enclosure_frac"] > 0.85

    pro_cat = pockets_2p4e[pockets_2p4e["domain_region"].str.contains("Prodomain")]
    assert not pro_cat.empty
    assert pro_cat["volume_A3"].max() > 150.0

    # Flat EGF-A PPI surface has much lower enclosure and depth than enclosed pockets.
    assert surf_2p4e["egfa_mean_enclosure_frac"] < 0.25
    assert surf_2p4e["egfa_mean_depth_A"] < 0.5
    assert surf_4nmx["egfa_mean_enclosure_frac"] < 0.25
    assert surf_4nmx["egfa_mean_depth_A"] < 0.5
    assert surf_4nmx["has_chrd_in_construct"] is False
    assert surf_4nmx["chrd_residues_modeled"] == 0

    # No invented binding free energy columns.
    forbidden = {"ddG", "dG", "delta_G", "KD_pred", "affinity_kcal_mol"}
    assert forbidden.isdisjoint(set(pockets_2p4e.columns))
    assert forbidden.isdisjoint(set(pockets_4nmx.columns))


def test_4nmx_pep2_8_peptide_control():
    res = pcs.analyze_peptide_control_4nmx(n_points=100)
    assert res["total_buried_A2"] > 300.0
    assert res["nonpolar_buried_A2"] > 150.0
    assert res["polar_buried_A2"] > 100.0


def test_figure_and_report_render_cleanly(tmp_path, three_structure_benchmark):
    summary, corr_df, residuals_df = three_structure_benchmark
    cfg_2p4e = next(c for c in pcs.ALL_STRUCTURE_CONFIGS if c.pdb_id == "2P4E")
    pockets_df, surf_2p4e = pcs.analyze_structure_cavities(cfg_2p4e, grid_spacing=1.0)
    surface_df = pd.DataFrame([surf_2p4e])

    fig_path = tmp_path / "test_fig.png"
    pcs.generate_study_figure(fig_path, residuals_df, corr_df, pockets_df, surface_df)
    payload = fig_path.read_bytes()
    assert payload[:8] == b"\x89PNG\r\n\x1a\n"
    assert len(payload) > 20_000

    report = pcs.build_study_report(
        pd.DataFrame(),
        summary,
        corr_df,
        residuals_df,
        pockets_df,
        surface_df,
        {"total_buried_A2": 380.0, "nonpolar_buried_A2": 230.0, "polar_buried_A2": 150.0},
    )
    assert "\u2014" not in report
    assert "\u2013" not in report
    assert "R194A" in report
    assert "S153A" in report
    assert "D374Y" in report


def test_committed_outputs_exist_and_are_consistent():
    if not RESULTS_DIR.exists():
        pytest.skip("structural_deep_study outputs not generated")
    expected_files = [
        "interface_per_structure_polarity_contacts.csv",
        "interface_polarity_and_contacts.csv",
        "kwon_2008_feature_correlations.csv",
        "kwon_2008_mutagenesis_residuals.csv",
        "pcsk9_pocket_catalog.csv",
        "pcsk9_domain_surface_comparison.csv",
        "pcsk9_structural_deep_study.png",
        "pcsk9_structural_deep_study_report.md",
    ]
    for fname in expected_files:
        path = RESULTS_DIR / fname
        assert path.is_file(), f"Missing output {path}"

    png_bytes = (RESULTS_DIR / "pcsk9_structural_deep_study.png").read_bytes()
    assert png_bytes[:8] == b"\x89PNG\r\n\x1a\n"
    assert len(png_bytes) > 50_000

    report = (RESULTS_DIR / "pcsk9_structural_deep_study_report.md").read_text(encoding="utf-8")
    assert "\u2014" not in report
    assert "\u2013" not in report

    surface_df = pd.read_csv(RESULTS_DIR / "pcsk9_domain_surface_comparison.csv")
    assert set(surface_df["pdb_id"]) == {"2P4E", "3BPS", "3GCX", "3P5C", "4NMX"}
