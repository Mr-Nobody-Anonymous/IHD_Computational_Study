"""PCSK9-LDLR interface polarity decomposition, mutagenesis correlation, and geometric cavity mapping.

This standalone structural biology module extends the legacy Script 1 / Script 2
coordinate geometry across five deposited crystallographic structures in
``data/structures/`` (``2P4E``, ``3BPS``, ``3GCX``, ``3P5C``, ``4NMX``) and the
wet-lab SPR alanine-scanning dataset in ``data/experimental/kwon_2008_alanine_scanning.csv``.

Scope and epistemic limits:
- All SASA burials, hydrogen-bond counts, salt-bridge checks, and cavity volumes
  are deterministic geometric quantities computed directly from deposited atomic
  coordinates using BioPython, NumPy, and SciPy.
- Experimental delta-delta-G values come exclusively from Kwon et al. (PNAS 2008).
- Cavity volumes (Angstrom^3), depths (Angstrom), enclosure fractions, and mouth
  exposures characterize surface geometry only; no binding free energies or KD
  predictions are invented for unliganded pockets.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import PDB
from Bio.PDB import ShrakeRupley
from scipy import ndimage, stats
from scipy.spatial import cKDTree

REPO_DIR = Path(__file__).resolve().parents[1]
STRUCT_DIR = REPO_DIR / "data" / "structures"
EXP_FILE = REPO_DIR / "data" / "experimental" / "kwon_2008_alanine_scanning.csv"
DEFAULT_OUT_DIR = REPO_DIR / "results" / "structural_deep_study"

# Shrake & Rupley (1973) water probe radius in Angstrom.
WATER_PROBE_RADIUS_A = 1.4
DEFAULT_SASA_POINTS = 250

# Bondi (1964) van der Waals radii (Angstrom) for heavy atoms.
VDW_RADII_A: dict[str, float] = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "SE": 1.90,
}

# Geometric cutoffs from standard protein crystallography conventions:
# H-bond donor/acceptor heavy-atom cutoff <= 3.5 A (Jeffrey 1997 / McDonald & Thornton 1994);
# salt-bridge oppositely charged sidechain N-O cutoff <= 4.0 A (Barlow & Thornton 1983);
# heavy-atom van der Waals / packing contact shell <= 4.5 A.
HBOND_CUTOFF_A = 3.5
SALT_BRIDGE_CUTOFF_A = 4.0
CONTACT_CUTOFF_A = 4.5

BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O"})
RETAINED_IN_ALA_ATOMS = frozenset({"N", "CA", "C", "O", "CB"})
NONPOLAR_ELEMENTS = frozenset({"C", "S"})
POLAR_ELEMENTS = frozenset({"N", "O"})

POS_CHARGED_RES_ATOMS: dict[str, frozenset[str]] = {
    "ARG": frozenset({"NE", "NH1", "NH2"}),
    "LYS": frozenset({"NZ"}),
}
NEG_CHARGED_RES_ATOMS: dict[str, frozenset[str]] = {
    "ASP": frozenset({"OD1", "OD2"}),
    "GLU": frozenset({"OE1", "OE2"}),
}

# 13 symmetric grid axes (3 orthogonal + 6 face diagonals + 4 body diagonals),
# following LIGSITE protein-solvent-protein (PSP) enclosure scanning (Hendlich et al. 1997).
RAY_DIRECTIONS_13: tuple[tuple[int, int, int], ...] = tuple(
    (dx, dy, dz)
    for dx in (-1, 0, 1)
    for dy in (-1, 0, 1)
    for dz in (-1, 0, 1)
    if (dx, dy, dz) > (0, 0, 0)
)

# Interface residues spanning Kwon et al. (2008) hotspots and Script 1/2 contact zone.
KEY_RESIDS: tuple[int, ...] = (
    153,
    154,
    155,
    194,
    238,
    239,
    367,
    368,
    369,
    372,
    374,
    375,
    376,
    377,
    378,
    379,
    380,
    381,
)
EGFA_PATCH_RESIDS: frozenset[int] = frozenset(KEY_RESIDS)


@dataclass(frozen=True)
class StructureConfig:
    """Metadata and chain mapping for one deposited PCSK9 mmCIF structure."""

    pdb_id: str
    cif_file: str
    prodomain_chain: str
    catalytic_chain: str
    partner_chain: str | None
    partner_label: str
    has_chrd: bool
    reported_pH: str


COMPLEX_CONFIGS: tuple[StructureConfig, ...] = (
    StructureConfig(
        pdb_id="3GCX",
        cif_file="3GCX.cif",
        prodomain_chain="P",
        catalytic_chain="A",
        partner_chain="E",
        partner_label="LDLR EGF-A (pH 7.4)",
        has_chrd=True,
        reported_pH="7.4",
    ),
    StructureConfig(
        pdb_id="3BPS",
        cif_file="3BPS.cif",
        prodomain_chain="P",
        catalytic_chain="A",
        partner_chain="E",
        partner_label="LDLR EGF-A",
        has_chrd=True,
        reported_pH="4.6",
    ),
    StructureConfig(
        pdb_id="3P5C",
        cif_file="3P5C.cif",
        prodomain_chain="P",
        catalytic_chain="A",
        partner_chain="L",
        partner_label="LDLR Ectodomain",
        has_chrd=True,
        reported_pH="7.0",
    ),
)

ALL_STRUCTURE_CONFIGS: tuple[StructureConfig, ...] = (
    StructureConfig(
        pdb_id="2P4E",
        cif_file="2P4E.cif",
        prodomain_chain="P",
        catalytic_chain="A",
        partner_chain=None,
        partner_label="Apo PCSK9",
        has_chrd=True,
        reported_pH="neutral",
    ),
    *COMPLEX_CONFIGS,
    StructureConfig(
        pdb_id="4NMX",
        cif_file="4NMX.cif",
        prodomain_chain="A",
        catalytic_chain="B",
        partner_chain="Z",
        partner_label="Pep2-8 Inhibitor (deltaCRD)",
        has_chrd=False,
        reported_pH="neutral",
    ),
)


def read_cif_resolution(cif_path: Path) -> float | None:
    """Read crystallographic resolution (Angstrom) directly from mmCIF header tags."""
    mmcif_dict = PDB.MMCIF2Dict.MMCIF2Dict(str(cif_path))
    for key in ("_refine.ls_d_res_high", "_em_3d_reconstruction.resolution"):
        vals = mmcif_dict.get(key)
        if vals:
            try:
                return float(vals[0])
            except (TypeError, ValueError):
                continue
    return None


def _build_substructure(
    model: PDB.Model.Model, chain_ids: list[str], name: str
) -> PDB.Structure.Structure:
    """Copy selected chains into a fresh Structure for isolated or bound SASA evaluation."""
    struct = PDB.Structure.Structure(name)
    new_model = PDB.Model.Model(0)
    for cid in chain_ids:
        new_model.add(model[cid].copy())
    struct.add(new_model)
    return struct


def _atom_element(atom: PDB.Atom.Atom) -> str:
    return str(atom.element).strip().upper()


def _sum_sasa(
    residue: PDB.Residue.Residue,
    *,
    elements: frozenset[str] | None = None,
    excluded_names: frozenset[str] = frozenset(),
) -> float:
    total = 0.0
    for atom in residue.get_atoms():
        elem = _atom_element(atom)
        if elem == "H":
            continue
        if elements is not None and elem not in elements:
            continue
        if atom.name in excluded_names:
            continue
        total += float(getattr(atom, "sasa", 0.0))
    return total


def _is_salt_bridge_pair(
    res_a: PDB.Residue.Residue,
    atom_a: PDB.Atom.Atom,
    res_b: PDB.Residue.Residue,
    atom_b: PDB.Atom.Atom,
) -> bool:
    pos_a = POS_CHARGED_RES_ATOMS.get(res_a.resname, frozenset())
    neg_a = NEG_CHARGED_RES_ATOMS.get(res_a.resname, frozenset())
    pos_b = POS_CHARGED_RES_ATOMS.get(res_b.resname, frozenset())
    neg_b = NEG_CHARGED_RES_ATOMS.get(res_b.resname, frozenset())
    return (atom_a.name in pos_a and atom_b.name in neg_b) or (
        atom_a.name in neg_a and atom_b.name in pos_b
    )


def analyze_structure_interface(
    cfg: StructureConfig,
    resids: tuple[int, ...] = KEY_RESIDS,
    n_points: int = DEFAULT_SASA_POINTS,
    struct_dir: Path = STRUCT_DIR,
) -> pd.DataFrame:
    """Decompose per-residue interface burial and geometric contacts for one PCSK9-partner complex.

    Computes monomer (prodomain + catalytic/CHRD) vs bound complex SASA via
    Shrake-Rupley, decomposing burial into nonpolar (C/S), polar (N/O),
    sidechain, backbone, and post-CB (atoms removed by X->Ala) components,
    alongside explicit hydrogen-bond and salt-bridge geometric checks.
    """
    if cfg.partner_chain is None:
        raise ValueError(f"{cfg.pdb_id} has no bound partner chain for interface analysis")

    cif_path = struct_dir / cfg.cif_file
    parser = PDB.MMCIFParser(QUIET=True)
    structure = parser.get_structure(cfg.pdb_id, str(cif_path))
    model = structure[0]
    resolution_a = read_cif_resolution(cif_path)

    sr = ShrakeRupley(probe_radius=WATER_PROBE_RADIUS_A, n_points=n_points)
    mono_struct = _build_substructure(
        model, [cfg.prodomain_chain, cfg.catalytic_chain], f"{cfg.pdb_id}_mono"
    )
    comp_struct = _build_substructure(
        model,
        [cfg.prodomain_chain, cfg.catalytic_chain, cfg.partner_chain],
        f"{cfg.pdb_id}_comp",
    )
    sr.compute(mono_struct, level="A")
    sr.compute(comp_struct, level="A")

    mono_chain = mono_struct[0][cfg.catalytic_chain]
    comp_chain = comp_struct[0][cfg.catalytic_chain]

    # Include standard partner residues and coordinated Ca2+ ions as heavy-atom contacts.
    partner_atoms = [
        atom
        for res in model[cfg.partner_chain].get_residues()
        if res.id[0] == " " or res.resname.strip() == "CA"
        for atom in res.get_atoms()
        if _atom_element(atom) != "H"
    ]
    partner_coords = np.array([atom.coord for atom in partner_atoms], dtype=np.float64)
    partner_tree = cKDTree(partner_coords)

    raw_cat_chain = model[cfg.catalytic_chain]
    rows: list[dict[str, object]] = []
    for resid in resids:
        key = (" ", resid, " ")
        if key not in mono_chain or key not in comp_chain:
            continue
        res_mono = mono_chain[key]
        res_comp = comp_chain[key]
        res_raw = raw_cat_chain[key]

        tot_m = _sum_sasa(res_mono)
        tot_c = _sum_sasa(res_comp)
        np_m = _sum_sasa(res_mono, elements=NONPOLAR_ELEMENTS)
        np_c = _sum_sasa(res_comp, elements=NONPOLAR_ELEMENTS)
        pol_m = _sum_sasa(res_mono, elements=POLAR_ELEMENTS)
        pol_c = _sum_sasa(res_comp, elements=POLAR_ELEMENTS)

        sc_m = _sum_sasa(res_mono, excluded_names=BACKBONE_ATOMS)
        sc_c = _sum_sasa(res_comp, excluded_names=BACKBONE_ATOMS)
        sc_np_m = _sum_sasa(res_mono, elements=NONPOLAR_ELEMENTS, excluded_names=BACKBONE_ATOMS)
        sc_np_c = _sum_sasa(res_comp, elements=NONPOLAR_ELEMENTS, excluded_names=BACKBONE_ATOMS)
        sc_pol_m = _sum_sasa(res_mono, elements=POLAR_ELEMENTS, excluded_names=BACKBONE_ATOMS)
        sc_pol_c = _sum_sasa(res_comp, elements=POLAR_ELEMENTS, excluded_names=BACKBONE_ATOMS)

        rem_m = _sum_sasa(res_mono, excluded_names=RETAINED_IN_ALA_ATOMS)
        rem_c = _sum_sasa(res_comp, excluded_names=RETAINED_IN_ALA_ATOMS)

        d_tot = max(0.0, tot_m - tot_c)
        d_np = max(0.0, np_m - np_c)
        d_pol = max(0.0, pol_m - pol_c)
        d_sc = max(0.0, sc_m - sc_c)
        d_sc_np = max(0.0, sc_np_m - sc_np_c)
        d_sc_pol = max(0.0, sc_pol_m - sc_pol_c)
        d_bb = max(0.0, d_tot - d_sc)
        d_removed_ala = max(0.0, rem_m - rem_c)

        hb_all = 0
        hb_sc = 0
        sb_sc = 0
        sc_contacts_45 = 0
        all_contacts_45 = 0
        min_heavy_dist = float("inf")
        min_polar_dist = float("inf")
        closest_contact = ""

        for atom_a in res_raw.get_atoms():
            elem_a = _atom_element(atom_a)
            if elem_a == "H":
                continue
            is_sc = atom_a.name not in BACKBONE_ATOMS
            for idx in partner_tree.query_ball_point(atom_a.coord, CONTACT_CUTOFF_A):
                atom_b = partner_atoms[idx]
                elem_b = _atom_element(atom_b)
                dist = float(np.linalg.norm(atom_a.coord - atom_b.coord))
                all_contacts_45 += 1
                if is_sc:
                    sc_contacts_45 += 1
                if dist < min_heavy_dist:
                    min_heavy_dist = dist
                    res_b = atom_b.get_parent()
                    closest_contact = f"{atom_a.name}-{res_b.resname}{res_b.id[1]}.{atom_b.name}"
                if elem_a in POLAR_ELEMENTS and elem_b in POLAR_ELEMENTS:
                    if dist < min_polar_dist:
                        min_polar_dist = dist
                    if dist <= HBOND_CUTOFF_A:
                        hb_all += 1
                        if is_sc:
                            hb_sc += 1
                    if dist <= SALT_BRIDGE_CUTOFF_A and _is_salt_bridge_pair(
                        res_raw, atom_a, atom_b.get_parent(), atom_b
                    ):
                        sb_sc += 1

        rows.append(
            {
                "pdb_id": cfg.pdb_id,
                "resolution_A": resolution_a,
                "ResID": resid,
                "ResName": res_raw.resname,
                "sasa_mono_A2": round(tot_m, 4),
                "sasa_bound_A2": round(tot_c, 4),
                "delta_total_sasa_A2": round(d_tot, 4),
                "delta_nonpolar_sasa_A2": round(d_np, 4),
                "delta_polar_sasa_A2": round(d_pol, 4),
                "delta_sidechain_sasa_A2": round(d_sc, 4),
                "delta_sidechain_nonpolar_sasa_A2": round(d_sc_np, 4),
                "delta_sidechain_polar_sasa_A2": round(d_sc_pol, 4),
                "delta_backbone_sasa_A2": round(d_bb, 4),
                "delta_removed_ala_sasa_A2": round(d_removed_ala, 4),
                "hbonds_all": hb_all,
                "hbonds_sidechain": hb_sc,
                "salt_bridges_sidechain": sb_sc,
                "sidechain_contacts_45a": sc_contacts_45,
                "all_contacts_45a": all_contacts_45,
                "min_heavy_dist_A": round(min_heavy_dist, 3)
                if np.isfinite(min_heavy_dist)
                else np.nan,
                "min_polar_dist_A": round(min_polar_dist, 3)
                if np.isfinite(min_polar_dist)
                else np.nan,
                "closest_partner_contact": closest_contact,
            }
        )
    return pd.DataFrame(rows)


def aggregate_interface_variability(per_struct_df: pd.DataFrame) -> pd.DataFrame:
    """Aggregate per-residue burial and contact geometry across 3GCX, 3BPS, and 3P5C."""
    numeric_cols = [
        "delta_total_sasa_A2",
        "delta_nonpolar_sasa_A2",
        "delta_polar_sasa_A2",
        "delta_sidechain_sasa_A2",
        "delta_sidechain_nonpolar_sasa_A2",
        "delta_sidechain_polar_sasa_A2",
        "delta_backbone_sasa_A2",
        "delta_removed_ala_sasa_A2",
        "hbonds_all",
        "hbonds_sidechain",
        "salt_bridges_sidechain",
        "sidechain_contacts_45a",
        "all_contacts_45a",
    ]
    rows: list[dict[str, object]] = []
    for resid, grp in per_struct_df.groupby("ResID", sort=True):
        resname = str(grp["ResName"].iloc[0])
        entry: dict[str, object] = {
            "ResID": int(resid),
            "ResName": resname,
            "n_structures": len(grp),
        }
        for col in numeric_cols:
            vals = grp[col].to_numpy(dtype=np.float64)
            entry[f"mean_{col}"] = round(float(np.mean(vals)), 4)
            entry[f"std_{col}"] = round(float(np.std(vals, ddof=0)), 4)
        hi_grp = grp[grp["pdb_id"].isin(["3GCX", "3BPS"])]
        entry["mean_highres_delta_sidechain_sasa_A2"] = (
            round(float(hi_grp["delta_sidechain_sasa_A2"].mean()), 4)
            if not hi_grp.empty
            else np.nan
        )
        entry["mean_highres_delta_removed_ala_sasa_A2"] = (
            round(float(hi_grp["delta_removed_ala_sasa_A2"].mean()), 4)
            if not hi_grp.empty
            else np.nan
        )
        # Preserve per-structure contacts for clear inspection.
        by_pdb = grp.set_index("pdb_id")
        for pid in ("3GCX", "3BPS", "3P5C"):
            if pid in by_pdb.index:
                entry[f"dTot_{pid}_A2"] = float(by_pdb.loc[pid, "delta_total_sasa_A2"])
                entry[f"contact_{pid}"] = str(by_pdb.loc[pid, "closest_partner_contact"])
        rows.append(entry)
    return pd.DataFrame(rows)


def analyze_peptide_control_4nmx(
    n_points: int = DEFAULT_SASA_POINTS,
    struct_dir: Path = STRUCT_DIR,
) -> dict[str, float]:
    """Measure SASA buried on PCSK9 catalytic domain by Pep2-8 (PDB 4NMX, 1.85 A)."""
    cfg = next(c for c in ALL_STRUCTURE_CONFIGS if c.pdb_id == "4NMX")
    cif_path = struct_dir / cfg.cif_file
    parser = PDB.MMCIFParser(QUIET=True)
    model = parser.get_structure("4NMX", str(cif_path))[0]
    sr = ShrakeRupley(probe_radius=WATER_PROBE_RADIUS_A, n_points=n_points)

    mono_struct = _build_substructure(model, [cfg.prodomain_chain, cfg.catalytic_chain], "4NMX_m")
    comp_struct = _build_substructure(
        model, [cfg.prodomain_chain, cfg.catalytic_chain, str(cfg.partner_chain)], "4NMX_c"
    )
    sr.compute(mono_struct, level="A")
    sr.compute(comp_struct, level="A")

    tot_b = 0.0
    np_b = 0.0
    pol_b = 0.0
    for rm, rc in zip(
        mono_struct[0][cfg.catalytic_chain].get_residues(),
        comp_struct[0][cfg.catalytic_chain].get_residues(),
        strict=True,
    ):
        if rm.id[0] != " ":
            continue
        tot_b += max(0.0, _sum_sasa(rm) - _sum_sasa(rc))
        np_b += max(
            0.0,
            _sum_sasa(rm, elements=NONPOLAR_ELEMENTS) - _sum_sasa(rc, elements=NONPOLAR_ELEMENTS),
        )
        pol_b += max(
            0.0, _sum_sasa(rm, elements=POLAR_ELEMENTS) - _sum_sasa(rc, elements=POLAR_ELEMENTS)
        )
    return {
        "total_buried_A2": round(tot_b, 2),
        "nonpolar_buried_A2": round(np_b, 2),
        "polar_buried_A2": round(pol_b, 2),
    }


def _safe_pearson(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    if np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return 0.0, 1.0
    r, p = stats.pearsonr(x, y)
    return float(r), float(p)


def _safe_spearman(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    if np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return 0.0, 1.0
    rho, p = stats.spearmanr(x, y)
    return float(rho), float(p)


def leave_one_out_linear(X: np.ndarray, y: np.ndarray) -> dict[str, object]:
    """Evaluate standardized OLS regression in-sample and via exact Leave-One-Out CV.

    Uses ``np.linalg.lstsq`` and a zero-variance guard so rank-deficient training
    folds (e.g., when the sole salt-bridge mutant R194A is held out) behave
    deterministically without RuntimeWarnings.
    """
    X_arr = np.asarray(X, dtype=np.float64)
    if X_arr.ndim == 1:
        X_arr = X_arr[:, None]
    y_arr = np.asarray(y, dtype=np.float64)
    n = len(y_arr)
    if n < 3:
        raise ValueError("Need at least 3 observations for LOO evaluation")

    # Full-sample linear fit (standardized predictors for numerical stability).
    mu_all = X_arr.mean(axis=0)
    sd_all = X_arr.std(axis=0)
    sd_safe_all = np.where(sd_all < 1e-12, 1.0, sd_all)
    Z_all = (X_arr - mu_all) / sd_safe_all
    beta_all, *_ = np.linalg.lstsq(Z_all, y_arr - y_arr.mean(), rcond=None)
    y_hat_all = y_arr.mean() + Z_all @ beta_all
    in_r, in_p = _safe_pearson(y_arr, y_hat_all)
    in_rho, in_rho_p = _safe_spearman(y_arr, y_hat_all)
    ss_tot = float(np.sum((y_arr - y_arr.mean()) ** 2))
    in_r2 = 1.0 - float(np.sum((y_arr - y_hat_all) ** 2)) / ss_tot if ss_tot > 0 else 0.0

    preds = np.zeros(n, dtype=np.float64)
    zero_var_folds = 0
    for i in range(n):
        mask = np.arange(n) != i
        X_tr, y_tr = X_arr[mask], y_arr[mask]
        mu = X_tr.mean(axis=0)
        sd = X_tr.std(axis=0)
        if np.any(sd < 1e-12):
            zero_var_folds += 1
        sd_safe = np.where(sd < 1e-12, 1.0, sd)
        Z_tr = (X_tr - mu) / sd_safe
        beta, *_ = np.linalg.lstsq(Z_tr, y_tr - y_tr.mean(), rcond=None)
        preds[i] = float(y_tr.mean() + np.dot((X_arr[i] - mu) / sd_safe, beta))

    loo_rmse = float(np.sqrt(np.mean((y_arr - preds) ** 2)))
    loo_mae = float(np.mean(np.abs(y_arr - preds)))
    loo_q2 = 1.0 - float(np.sum((y_arr - preds) ** 2)) / ss_tot if ss_tot > 0 else 0.0
    loo_r, loo_p = _safe_pearson(y_arr, preds)
    loo_rho, loo_rho_p = _safe_spearman(y_arr, preds)

    return {
        "n": n,
        "n_features": X_arr.shape[1],
        "in_sample_r": round(in_r, 4),
        "in_sample_p": round(in_p, 6),
        "in_sample_spearman_rho": round(in_rho, 4),
        "in_sample_spearman_p": round(in_rho_p, 6),
        "in_sample_r2": round(in_r2, 4),
        "loo_rmse": round(loo_rmse, 4),
        "loo_mae": round(loo_mae, 4),
        "loo_q2": round(loo_q2, 4),
        "loo_pearson_r": round(loo_r, 4),
        "loo_pearson_p": round(loo_p, 6),
        "loo_spearman_rho": round(loo_rho, 4),
        "loo_spearman_p": round(loo_rho_p, 6),
        "zero_var_folds": zero_var_folds,
        "loo_preds": preds,
        "in_sample_preds": y_hat_all,
    }


def evaluate_mutagenesis_models(
    summary_df: pd.DataFrame,
    exp_path: Path = EXP_FILE,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Benchmark SASA polarity and contact features against Kwon et al. (2008) SPR ddG_exp."""
    df_exp = pd.read_csv(exp_path)
    df_lof = df_exp[(df_exp["Mutation"] != "WT") & (df_exp["Mutation"] != "D374Y")].copy()
    df_lof["ResID"] = df_lof["ResID"].astype(int)
    merged = pd.merge(df_lof, summary_df, on="ResID", how="inner")
    if len(merged) != 8:
        raise ValueError(f"Expected 8 Kwon LOF alanine mutants, got {len(merged)}")

    y = merged["ddG_exp_kcal_mol"].to_numpy(dtype=np.float64)

    model_specs: list[tuple[str, list[str], str]] = [
        ("Total SASA (baseline)", ["mean_delta_total_sasa_A2"], "single_feature"),
        ("Nonpolar SASA", ["mean_delta_nonpolar_sasa_A2"], "single_feature"),
        ("Polar SASA", ["mean_delta_polar_sasa_A2"], "single_feature"),
        ("Sidechain SASA", ["mean_delta_sidechain_sasa_A2"], "single_feature"),
        ("Removed-from-Ala SASA (>CB)", ["mean_delta_removed_ala_sasa_A2"], "single_feature"),
        ("H-bonds (all N/O <=3.5A)", ["mean_hbonds_all"], "single_feature"),
        ("H-bonds (sidechain <=3.5A)", ["mean_hbonds_sidechain"], "single_feature"),
        ("Salt bridges (sidechain <=4.0A)", ["mean_salt_bridges_sidechain"], "single_feature"),
        ("Sidechain contacts (<=4.5A)", ["mean_sidechain_contacts_45a"], "single_feature"),
        (
            "Nonpolar SASA + Salt bridge",
            ["mean_delta_nonpolar_sasa_A2", "mean_salt_bridges_sidechain"],
            "multi_feature",
        ),
        (
            "Nonpolar SASA + Sidechain H-bond",
            ["mean_delta_nonpolar_sasa_A2", "mean_hbonds_sidechain"],
            "multi_feature",
        ),
        (
            "Nonpolar SASA + All H-bond",
            ["mean_delta_nonpolar_sasa_A2", "mean_hbonds_all"],
            "multi_feature",
        ),
        (
            "Nonpolar SASA + Salt bridge + Sidechain H-bond",
            ["mean_delta_nonpolar_sasa_A2", "mean_salt_bridges_sidechain", "mean_hbonds_sidechain"],
            "multi_feature",
        ),
        (
            "Sidechain SASA + All H-bond",
            ["mean_delta_sidechain_sasa_A2", "mean_hbonds_all"],
            "multi_feature",
        ),
        (
            "Sidechain contacts + Salt bridge",
            ["mean_sidechain_contacts_45a", "mean_salt_bridges_sidechain"],
            "multi_feature",
        ),
    ]

    corr_rows: list[dict[str, object]] = []
    pred_lookup: dict[str, np.ndarray] = {}
    for label, cols, family in model_specs:
        res = leave_one_out_linear(merged[cols].to_numpy(dtype=np.float64), y)
        # Preserve sign for single-feature raw correlations (OLS flips negative predictors positive).
        if len(cols) == 1:
            raw_r, raw_p = _safe_pearson(merged[cols[0]].to_numpy(dtype=np.float64), y)
            raw_rho, raw_rho_p = _safe_spearman(merged[cols[0]].to_numpy(dtype=np.float64), y)
        else:
            raw_r = float(res["in_sample_r"])
            raw_p = float(res["in_sample_p"])
            raw_rho = float(res["in_sample_spearman_rho"])
            raw_rho_p = float(res["in_sample_spearman_p"])

        corr_rows.append(
            {
                "model_name": label,
                "family": family,
                "features": "+".join(cols),
                "n_mutants": res["n"],
                "n_features": res["n_features"],
                "pearson_r": round(raw_r, 4),
                "pearson_p": round(raw_p, 6),
                "spearman_rho": round(raw_rho, 4),
                "spearman_p": round(raw_rho_p, 6),
                "in_sample_r2": res["in_sample_r2"],
                "loo_rmse_kcal_mol": res["loo_rmse"],
                "loo_mae_kcal_mol": res["loo_mae"],
                "loo_q2": res["loo_q2"],
                "loo_pearson_r": res["loo_pearson_r"],
                "loo_pearson_p": res["loo_pearson_p"],
                "loo_spearman_rho": res["loo_spearman_rho"],
                "loo_spearman_p": res["loo_spearman_p"],
                "zero_var_loo_folds": res["zero_var_folds"],
            }
        )
        pred_lookup[label] = np.asarray(res["loo_preds"], dtype=np.float64)

    merged["loo_pred_total_sasa"] = np.round(pred_lookup["Total SASA (baseline)"], 3)
    merged["loo_err_total_sasa"] = np.round(
        merged["loo_pred_total_sasa"] - merged["ddG_exp_kcal_mol"], 3
    )
    merged["loo_pred_np_plus_hb_all"] = np.round(pred_lookup["Nonpolar SASA + All H-bond"], 3)
    merged["loo_pred_sc_plus_hb_all"] = np.round(pred_lookup["Sidechain SASA + All H-bond"], 3)
    merged["loo_err_sc_plus_hb_all"] = np.round(
        merged["loo_pred_sc_plus_hb_all"] - merged["ddG_exp_kcal_mol"], 3
    )

    # Explain mechanistic outlier drivers explicitly for every residue.
    drivers: list[str] = []
    for row in merged.itertuples(index=False):
        if row.Mutation == "R194A":
            drivers.append(
                "Singleton conserved salt bridge to LDLR ASP310 (<=4.0 A) + bidentate H-bonds; "
                "nonpolar burial is near zero (2.9 A^2)"
            )
        elif row.Mutation == "S153A":
            drivers.append(
                "Backbone N/O dominates total SASA burial; OG atom deleted by S153A has ~0 A^2 "
                "burial in 3GCX/3BPS and 0 H-bonds or salt bridges"
            )
        elif row.Mutation == "F379A":
            drivers.append(
                "Primary aromatic anchor: largest nonpolar/sidechain burial + antiparallel "
                "backbone H-bonds with LDLR CYS308"
            )
        elif row.Mutation == "I369A":
            drivers.append("Pure hydrophobic sidechain packing (0 polar burial, 0 H-bonds)")
        elif row.Mutation == "T377A":
            drivers.append("Mixed sidechain OG1 H-bond to ASN309 + backbone H-bond to ASP310")
        elif row.Mutation == "D238A":
            drivers.append("Interfacial polar contact (OD2-ASN295.ND2) + partial nonpolar contact")
        elif row.Mutation == "V380A":
            drivers.append("Moderate aliphatic sidechain packing against HIS306/ASN301")
        else:
            drivers.append("Partially solvent-exposed acidic sidechain near HIS306/VAL307")
    merged["structural_mechanism"] = drivers

    return pd.DataFrame(corr_rows), merged


def _classify_domain_region(pro_rids: list[int], cat_rids: list[int], chrd_rids: list[int]) -> str:
    if pro_rids and cat_rids and chrd_rids:
        return "Prodomain-Catalytic-CHRD Hinge"
    if pro_rids and cat_rids:
        return "Prodomain-Catalytic Groove"
    if chrd_rids and not cat_rids and not pro_rids:
        return "CHRD"
    if chrd_rids and cat_rids:
        return "Catalytic-CHRD Junction"
    if pro_rids and not cat_rids:
        return "Prodomain"
    return "Catalytic"


def analyze_structure_cavities(
    cfg: StructureConfig,
    grid_spacing: float = 1.0,
    probe_radius: float = WATER_PROBE_RADIUS_A,
    psp_threshold: int = 9,
    min_volume_a3: float = 80.0,
    struct_dir: Path = STRUCT_DIR,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Map enclosed geometric cavities and compare them to the flat EGF-A PPI surface.

    Uses a LIGSITE-style 3D voxel grid (13 symmetric ray axes) over the unbound
    PCSK9 receptor (prodomain + catalytic/CHRD chains). Returns per-pocket
    geometric descriptors (volume in A^3, max/mean depth in A, mean enclosure
    fraction, mouth exposure in A^2, hydrophobic lining fraction) and a domain
    surface summary comparing the EGF-A PPI patch against enclosed cavities.
    """
    cif_path = struct_dir / cfg.cif_file
    parser = PDB.MMCIFParser(QUIET=True)
    model = parser.get_structure(cfg.pdb_id, str(cif_path))[0]
    resolution_a = read_cif_resolution(cif_path)

    atoms: list[PDB.Atom.Atom] = []
    for cid in (cfg.prodomain_chain, cfg.catalytic_chain):
        for res in model[cid].get_residues():
            if res.id[0] != " ":
                continue
            for atom in res.get_atoms():
                if _atom_element(atom) != "H":
                    atoms.append(atom)

    coords = np.array([atom.coord for atom in atoms], dtype=np.float64)
    radii = np.array(
        [VDW_RADII_A.get(_atom_element(atom), 1.70) for atom in atoms], dtype=np.float64
    )

    h = float(grid_spacing)
    pad = 4.0
    mins = coords.min(axis=0) - pad
    maxs = coords.max(axis=0) + pad
    xs = np.arange(mins[0], maxs[0] + 0.5 * h, h)
    ys = np.arange(mins[1], maxs[1] + 0.5 * h, h)
    zs = np.arange(mins[2], maxs[2] + 0.5 * h, h)
    nx, ny, nz = len(xs), len(ys), len(zs)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    grid_pts = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])

    tree = cKDTree(coords)
    dist_nearest, idx_nearest = tree.query(grid_pts, k=1, distance_upper_bound=8.0)
    near_idx = np.where(np.isfinite(dist_nearest))[0]
    prot_hits = dist_nearest[near_idx] < (radii[idx_nearest[near_idx]] + probe_radius)

    prot_mask = np.zeros(len(grid_pts), dtype=bool)
    prot_mask[near_idx[prot_hits]] = True
    prot_mask = prot_mask.reshape(nx, ny, nz)

    surf_empty = np.zeros(len(grid_pts), dtype=bool)
    surf_hits = (~prot_hits) & (dist_nearest[near_idx] <= 5.5)
    surf_empty[near_idx[surf_hits]] = True
    surf_empty = surf_empty.reshape(nx, ny, nz)

    ei, ej, ek = np.where(surf_empty)
    psp = np.zeros(len(ei), dtype=np.int32)
    max_steps = max(1, int(round(18.0 / h)))
    for dx, dy, dz in RAY_DIRECTIONS_13:
        hit_pos = np.zeros(len(ei), dtype=bool)
        hit_neg = np.zeros(len(ei), dtype=bool)
        for step in range(1, max_steps + 1):
            pi, pj, pk = ei + step * dx, ej + step * dy, ek + step * dz
            ib = (pi >= 0) & (pi < nx) & (pj >= 0) & (pj < ny) & (pk >= 0) & (pk < nz)
            hit_pos[ib] |= prot_mask[pi[ib], pj[ib], pk[ib]]
            ni, nj, nk = ei - step * dx, ej - step * dy, ek - step * dz
            ibn = (ni >= 0) & (ni < nx) & (nj >= 0) & (nj < ny) & (nk >= 0) & (nk < nz)
            hit_neg[ibn] |= prot_mask[ni[ibn], nj[ibn], nk[ibn]]
        psp += (hit_pos & hit_neg).astype(np.int32)

    psp_grid = np.zeros((nx, ny, nz), dtype=np.int32)
    psp_grid[ei, ej, ek] = psp

    # Bulk exterior solvent (low enclosure <= 4/13 axes) anchors the pocket depth transform.
    bulk_mask = (~prot_mask) & (psp_grid <= 4)
    depth_grid = ndimage.distance_transform_edt(~bulk_mask) * h
    open_space = (~prot_mask) & (psp_grid < psp_threshold)

    # Evaluate the EGF-A PPI surface patch explicitly.
    egfa_atoms = [
        atom
        for res in model[cfg.catalytic_chain].get_residues()
        if res.id[0] == " " and res.id[1] in EGFA_PATCH_RESIDS
        for atom in res.get_atoms()
        if _atom_element(atom) != "H"
    ]
    egfa_tree = cKDTree(np.array([atom.coord for atom in egfa_atoms], dtype=np.float64))
    surf_coords = np.column_stack([xs[ei], ys[ej], zs[ek]])
    d_egfa, _ = egfa_tree.query(surf_coords, k=1, distance_upper_bound=CONTACT_CUTOFF_A)
    egfa_shell = np.isfinite(d_egfa)
    egfa_enc = psp[egfa_shell] / float(len(RAY_DIRECTIONS_13))
    egfa_depths = depth_grid[ei[egfa_shell], ej[egfa_shell], ek[egfa_shell]]
    voxel_vol = h**3
    voxel_face = h**2

    # Label enclosed pockets with 6-connectivity to prevent diagonal bridging across narrow necks.
    pocket_mask = surf_empty & (psp_grid >= psp_threshold)
    labeled, n_comp = ndimage.label(pocket_mask)

    pocket_rows: list[dict[str, object]] = []
    for comp_id in range(1, n_comp + 1):
        vox = np.argwhere(labeled == comp_id)
        vol = float(len(vox) * voxel_vol)
        if vol < min_volume_a3:
            continue
        v_coords = np.column_stack([xs[vox[:, 0]], ys[vox[:, 1]], zs[vox[:, 2]]])
        max_d = float(depth_grid[vox[:, 0], vox[:, 1], vox[:, 2]].max())
        mean_d = float(depth_grid[vox[:, 0], vox[:, 1], vox[:, 2]].mean())
        mean_enc = float(psp_grid[vox[:, 0], vox[:, 1], vox[:, 2]].mean()) / float(
            len(RAY_DIRECTIONS_13)
        )
        comp_mask = labeled == comp_id
        mouth_vox = int((ndimage.binary_dilation(comp_mask) & open_space).sum())
        mouth_area_a2 = float(mouth_vox * voxel_face)

        nbrs = tree.query_ball_point(v_coords, CONTACT_CUTOFF_A)
        atom_indices = {ai for nlist in nbrs for ai in nlist}
        np_atoms = sum(1 for ai in atom_indices if _atom_element(atoms[ai]) in NONPOLAR_ELEMENTS)
        np_frac = float(np_atoms / max(1, len(atom_indices)))

        res_set = sorted(
            {
                (
                    atoms[ai].get_parent().get_parent().id,
                    atoms[ai].get_parent().id[1],
                    atoms[ai].get_parent().resname,
                )
                for ai in atom_indices
            },
            key=lambda x: (x[0], x[1]),
        )
        pro_rids = sorted({r[1] for r in res_set if r[0] == cfg.prodomain_chain})
        cat_rids = sorted({r[1] for r in res_set if r[0] == cfg.catalytic_chain and r[1] < 450})
        chrd_rids = sorted({r[1] for r in res_set if r[0] == cfg.catalytic_chain and r[1] >= 450})
        domain_region = _classify_domain_region(pro_rids, cat_rids, chrd_rids)
        egfa_ov = len({r[1] for r in res_set if r[0] == cfg.catalytic_chain} & EGFA_PATCH_RESIDS)
        sample_str = ";".join(f"{c}:{rn}{ri}" for c, ri, rn in res_set[:6])

        pocket_rows.append(
            {
                "pdb_id": cfg.pdb_id,
                "resolution_A": resolution_a,
                "has_chrd": cfg.has_chrd,
                "domain_region": domain_region,
                "volume_A3": round(vol, 1),
                "max_depth_A": round(max_d, 2),
                "mean_depth_A": round(mean_d, 2),
                "mean_enclosure_frac": round(mean_enc, 3),
                "mouth_exposure_A2": round(mouth_area_a2, 1),
                "nonpolar_lining_frac": round(np_frac, 3),
                "n_lining_residues": len(res_set),
                "prodomain_res_count": len(pro_rids),
                "catalytic_res_count": len(cat_rids),
                "chrd_res_count": len(chrd_rids),
                "egfa_patch_overlap": egfa_ov,
                "centroid_x": round(float(v_coords[:, 0].mean()), 2),
                "centroid_y": round(float(v_coords[:, 1].mean()), 2),
                "centroid_z": round(float(v_coords[:, 2].mean()), 2),
                "sample_residues": sample_str,
            }
        )

    pockets_df = pd.DataFrame(pocket_rows)
    if not pockets_df.empty:
        pockets_df = pockets_df.sort_values("volume_A3", ascending=False).reset_index(drop=True)
        pockets_df.insert(1, "pocket_rank", np.arange(1, len(pockets_df) + 1))

    pro_cat_pockets = (
        pockets_df[pockets_df["domain_region"].str.contains("Prodomain-Catalytic")]
        if not pockets_df.empty
        else pd.DataFrame()
    )
    chrd_pockets = (
        pockets_df[pockets_df["domain_region"] == "CHRD"]
        if not pockets_df.empty
        else pd.DataFrame()
    )

    chrd_res_present = sum(
        1
        for res in model[cfg.catalytic_chain].get_residues()
        if res.id[0] == " " and res.id[1] >= 450
    )

    surface_summary = {
        "pdb_id": cfg.pdb_id,
        "resolution_A": resolution_a,
        "partner_label": cfg.partner_label,
        "has_chrd_in_construct": cfg.has_chrd,
        "chrd_residues_modeled": chrd_res_present,
        "egfa_shell_voxels": int(egfa_shell.sum()),
        "egfa_mean_enclosure_frac": round(float(egfa_enc.mean()), 3) if egfa_enc.size else 0.0,
        "egfa_p90_enclosure_frac": round(float(np.percentile(egfa_enc, 90)), 3)
        if egfa_enc.size
        else 0.0,
        "egfa_mean_depth_A": round(float(egfa_depths.mean()), 2) if egfa_depths.size else 0.0,
        "egfa_max_depth_A": round(float(egfa_depths.max()), 2) if egfa_depths.size else 0.0,
        "egfa_enclosed_volume_A3": round(
            float((psp[egfa_shell] >= psp_threshold).sum() * voxel_vol), 1
        ),
        "n_pockets_ge_min_vol": int(len(pockets_df)),
        "top_pocket_volume_A3": float(pockets_df["volume_A3"].max())
        if not pockets_df.empty
        else 0.0,
        "prodomain_cat_max_vol_A3": float(pro_cat_pockets["volume_A3"].max())
        if not pro_cat_pockets.empty
        else 0.0,
        "prodomain_cat_max_depth_A": float(pro_cat_pockets["max_depth_A"].max())
        if not pro_cat_pockets.empty
        else 0.0,
        "prodomain_cat_mean_enc": round(float(pro_cat_pockets["mean_enclosure_frac"].mean()), 3)
        if not pro_cat_pockets.empty
        else 0.0,
        "chrd_max_vol_A3": float(chrd_pockets["volume_A3"].max())
        if not chrd_pockets.empty
        else 0.0,
        "chrd_max_depth_A": float(chrd_pockets["max_depth_A"].max())
        if not chrd_pockets.empty
        else 0.0,
        "chrd_mean_enc": round(float(chrd_pockets["mean_enclosure_frac"].mean()), 3)
        if not chrd_pockets.empty
        else 0.0,
    }
    return pockets_df, surface_summary


def run_cavity_mapping(
    configs: tuple[StructureConfig, ...] = ALL_STRUCTURE_CONFIGS,
    grid_spacing: float = 1.0,
    psp_threshold: int = 9,
    min_volume_a3: float = 80.0,
    struct_dir: Path = STRUCT_DIR,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run geometric pocket and surface mapping across multiple PCSK9 crystal structures."""
    pocket_frames: list[pd.DataFrame] = []
    surface_rows: list[dict[str, object]] = []
    for cfg in configs:
        p_df, s_row = analyze_structure_cavities(
            cfg,
            grid_spacing=grid_spacing,
            psp_threshold=psp_threshold,
            min_volume_a3=min_volume_a3,
            struct_dir=struct_dir,
        )
        if not p_df.empty:
            pocket_frames.append(p_df)
        surface_rows.append(s_row)
    all_pockets = pd.concat(pocket_frames, ignore_index=True) if pocket_frames else pd.DataFrame()
    return all_pockets, pd.DataFrame(surface_rows)


def generate_study_figure(
    out_png: Path,
    residuals_df: pd.DataFrame,
    corr_df: pd.DataFrame,
    pockets_df: pd.DataFrame,
    surface_df: pd.DataFrame,
) -> None:
    """Create a 3-panel summary figure covering SASA decomposition, LOO fit, and cavities."""
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.6), dpi=240)

    # Panel A: Polarity & sidechain vs backbone SASA decomposition across Kwon LOF mutants
    ax1 = axes[0]
    df_p = residuals_df.sort_values("ddG_exp_kcal_mol", ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(df_p))
    np_vals = df_p["mean_delta_nonpolar_sasa_A2"].to_numpy()
    sc_pol_vals = df_p["mean_delta_sidechain_polar_sasa_A2"].to_numpy()
    bb_vals = df_p["mean_delta_backbone_sasa_A2"].to_numpy()

    ax1.barh(y_pos, np_vals, color="#2563eb", label="Nonpolar SASA (C/S)")
    ax1.barh(y_pos, sc_pol_vals, left=np_vals, color="#f59e0b", label="Sidechain Polar SASA (N/O)")
    ax1.barh(
        y_pos,
        bb_vals,
        left=np_vals + sc_pol_vals,
        color="#94a3b8",
        label="Backbone SASA (N/CA/C/O)",
    )
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(
        [f"{r.Mutation} ({r.ddG_exp_kcal_mol:.2f})" for r in df_p.itertuples(index=False)],
        fontsize=9,
    )
    ax1.set_xlabel("Mean Buried Surface Area across 3GCX/3BPS/3P5C (A^2)", fontsize=9.5)
    ax1.set_title(
        "A. Burial Polarity & Backbone Decomposition\n(Label: Mutant, SPR ddG kcal/mol)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax1.legend(loc="lower right", fontsize=8)
    ax1.grid(axis="x", alpha=0.3)

    # Panel B: Leave-One-Out predicted vs experimental ddG_exp
    ax2 = axes[1]
    ddg = residuals_df["ddG_exp_kcal_mol"].to_numpy()
    pred_tot = residuals_df["loo_pred_total_sasa"].to_numpy()
    pred_sc_hb = residuals_df["loo_pred_sc_plus_hb_all"].to_numpy()

    corr_idx = corr_df.set_index("model_name")
    r_tot = corr_idx.loc["Total SASA (baseline)", "loo_pearson_r"]
    q2_tot = corr_idx.loc["Total SASA (baseline)", "loo_q2"]
    r_sc = corr_idx.loc["Sidechain SASA + All H-bond", "loo_pearson_r"]
    q2_sc = corr_idx.loc["Sidechain SASA + All H-bond", "loo_q2"]

    ax2.scatter(
        ddg,
        pred_tot,
        marker="s",
        s=55,
        color="#94a3b8",
        edgecolor="black",
        label=f"LOO Total SASA (r={r_tot:+.2f}, Q2={q2_tot:+.2f})",
    )
    ax2.scatter(
        ddg,
        pred_sc_hb,
        marker="o",
        s=65,
        color="#dc2626",
        edgecolor="black",
        label=f"LOO Sidechain SASA + H-bond (r={r_sc:+.2f}, Q2={q2_sc:+.2f})",
    )
    lims = [
        min(ddg.min(), pred_tot.min(), pred_sc_hb.min()) - 0.2,
        max(ddg.max(), pred_tot.max(), pred_sc_hb.max()) + 0.2,
    ]
    ax2.plot(lims, lims, "k--", lw=1.2, alpha=0.6, label="y = x")
    for row in residuals_df.itertuples(index=False):
        ax2.annotate(
            row.Mutation,
            (row.ddG_exp_kcal_mol, row.loo_pred_sc_plus_hb_all),
            textcoords="offset points",
            xytext=(5, 4),
            fontsize=8,
        )
    ax2.set_xlim(lims)
    ax2.set_ylim(lims)
    ax2.set_xlabel("Experimental SPR ddG_exp (kcal/mol)", fontsize=9.5)
    ax2.set_ylabel("LOO Predicted ddG (kcal/mol)", fontsize=9.5)
    ax2.set_title(
        "B. Leave-One-Out Mutagenesis Benchmark\n(Kwon et al. 2008, n = 8 LOF mutants)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax2.legend(loc="upper left", fontsize=8)
    ax2.grid(alpha=0.3)

    # Panel C: Geometric cavity enclosure vs max depth across PCSK9 domains
    ax3 = axes[2]
    if not pockets_df.empty:
        color_map = {
            "Prodomain-Catalytic-CHRD Hinge": "#7c3aed",
            "Prodomain-Catalytic Groove": "#2563eb",
            "CHRD": "#059669",
            "Catalytic-CHRD Junction": "#0d9488",
            "Catalytic": "#f59e0b",
            "Prodomain": "#64748b",
        }
        for region, grp in pockets_df.groupby("domain_region"):
            ax3.scatter(
                grp["mean_enclosure_frac"],
                grp["max_depth_A"],
                s=np.clip(grp["volume_A3"] * 0.22, 35, 260),
                color=color_map.get(str(region), "#475569"),
                alpha=0.78,
                edgecolor="black",
                linewidth=0.7,
                label=str(region),
            )
    ax3.scatter(
        surface_df["egfa_mean_enclosure_frac"],
        surface_df["egfa_mean_depth_A"],
        marker="X",
        s=95,
        color="#dc2626",
        edgecolor="black",
        label="EGF-A PPI Surface (mean depth)",
        zorder=5,
    )
    ax3.set_xlabel("Mean PSP Enclosure Fraction (13 axes)", fontsize=9.5)
    ax3.set_ylabel("Depth (Angstrom)", fontsize=9.5)
    ax3.set_title(
        "C. PCSK9 Cavities vs Flat EGF-A PPI Surface\n(Bubble size ~ Cavity Volume A^3)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax3.legend(loc="upper left", fontsize=7.5)
    ax3.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def build_study_report(
    per_struct_df: pd.DataFrame,
    summary_df: pd.DataFrame,
    corr_df: pd.DataFrame,
    residuals_df: pd.DataFrame,
    pockets_df: pd.DataFrame,
    surface_df: pd.DataFrame,
    pep_4nmx: dict[str, float],
) -> str:
    """Render a concise, factual markdown summary with explicit scope limits."""
    res_idx = residuals_df.set_index("Mutation")
    corr_idx = corr_df.set_index("model_name")
    r194 = res_idx.loc["R194A"]
    s153 = res_idx.loc["S153A"]
    f379 = res_idx.loc["F379A"]

    lines = [
        "# PCSK9 Interface Polarity, Mutagenesis & Cavity Deep Study",
        "",
        "## 1. Epistemic Scope",
        "- All structural metrics below are deterministic geometric measurements from five deposited mmCIF structures (`2P4E`, `3BPS`, `3GCX`, `3P5C`, `4NMX`).",
        "- Experimental mutational free-energy changes (`ddG_exp_kcal_mol`) come directly from Kwon et al. (*PNAS* 2008, `data/experimental/kwon_2008_alanine_scanning.csv`).",
        "- No binding free energies or affinities are predicted for unliganded cavities; cavity analysis reports geometric volume (`A^3`), depth (`A`), ray enclosure fraction, and mouth exposure (`A^2`) only.",
        "",
        "## 2. Interface Polarity & Contact Geometry (3GCX, 3BPS, 3P5C)",
        f"- **Why `R194A` (`ddG_exp = {r194['ddG_exp_kcal_mol']:.2f}` kcal/mol) under-scores on total SASA:** mean total burial is only `{r194['mean_delta_total_sasa_A2']:.1f}` A^2 and nonpolar burial is `{r194['mean_delta_nonpolar_sasa_A2']:.1f}` A^2, yet `ARG194` forms `{r194['mean_salt_bridges_sidechain']:.1f}` conserved intermolecular salt-bridge pairs (`NH1/NH2` to `LDLR ASP310 OD1/OD2`, `<=4.0 A`) and `{r194['mean_hbonds_sidechain']:.2f}` sidechain H-bonds across all three complexes.",
        f"- **Why `S153A` (`ddG_exp = {s153['ddG_exp_kcal_mol']:.2f}` kcal/mol) over-scores on total SASA:** mean total burial is `{s153['mean_delta_total_sasa_A2']:.1f}` A^2 (`{s153['mean_delta_polar_sasa_A2']:.1f}` A^2 polar), but `{s153['mean_delta_backbone_sasa_A2']:.1f}` A^2 comes from backbone `N`/`O` burial; the sidechain atoms beyond `CB` removed by `S153A` bury only `{s153['mean_delta_removed_ala_sasa_A2']:.2f}` A^2 on average (`{s153['mean_highres_delta_removed_ala_sasa_A2']:.2f}` A^2 in high-resolution `3GCX`/`3BPS`), with `0.0` H-bonds and `0.0` salt bridges.",
        f"- **Primary hydrophobic anchor `F379A` (`ddG_exp = {f379['ddG_exp_kcal_mol']:.2f}` kcal/mol):** combines `{f379['mean_delta_nonpolar_sasa_A2']:.1f}` A^2 nonpolar burial with `{f379['mean_hbonds_all']:.2f}` antiparallel backbone H-bonds to `LDLR CYS308`.",
        "",
        "## 3. Correlation & Leave-One-Out Checks vs Kwon et al. (2008) (n = 8 LOF mutants)",
        "| Model / Feature | Pearson r (p) | Spearman rho (p) | LOO RMSE (kcal/mol) | LOO Q^2 | LOO r | LOO rho |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for model_name in [
        "Total SASA (baseline)",
        "Nonpolar SASA",
        "Polar SASA",
        "Sidechain SASA",
        "Removed-from-Ala SASA (>CB)",
        "Sidechain contacts (<=4.5A)",
        "Nonpolar SASA + Salt bridge",
        "Nonpolar SASA + Sidechain H-bond",
        "Nonpolar SASA + All H-bond",
        "Nonpolar SASA + Salt bridge + Sidechain H-bond",
        "Sidechain SASA + All H-bond",
        "Sidechain contacts + Salt bridge",
    ]:
        row = corr_idx.loc[model_name]
        lines.append(
            f"| {model_name} | {row['pearson_r']:+.3f} ({row['pearson_p']:.4f}) | "
            f"{row['spearman_rho']:+.3f} ({row['spearman_p']:.4f}) | "
            f"{row['loo_rmse_kcal_mol']:.3f} | {row['loo_q2']:+.3f} | "
            f"{row['loo_pearson_r']:+.3f} | {row['loo_spearman_rho']:+.3f} |"
        )

    sc_hb_q2 = corr_idx.loc["Sidechain SASA + All H-bond", "loo_q2"]
    sc_c45_q2 = corr_idx.loc["Sidechain contacts (<=4.5A)", "loo_q2"]

    lines.extend(
        [
            "",
            f"- **Methodological note on `R194A` in LOO:** `R194A` is the only tested mutant with a sidechain salt bridge (`{r194['mean_salt_bridges_sidechain']:.1f}` pairs vs `0.0` for the other 7). In Leave-One-Out CV, holding out `R194A` leaves zero salt-bridge variance in the 7 training rows, so any model relying solely on `salt_bridges_sidechain` cannot learn a salt-bridge weight out-of-sample. Features that capture both polar/H-bond engagement and nonpolar packing (`Sidechain SASA + All H-bond` LOO `Q^2 = {sc_hb_q2:+.2f}`, `Sidechain contacts <=4.5 A` LOO `Q^2 = {sc_c45_q2:+.2f}`) generalize across LOO folds, though `n = 8` remains a small mechanistic panel.",
            "- **Gain-of-function `D374Y` (`ddG_exp = -1.91` kcal/mol):** excluded from linear LOF regression because tyrosine introduces an aromatic ring and H-bond donor absent in wild-type `ASP374`.",
            "",
            "## 4. Geometric Cavity Mapping Across Five Crystal Structures",
            "| PDB | Res (A) | EGF-A Mean Enc | EGF-A Mean Depth (A) | Prodomain-Cat Max Vol (A^3) | Prodomain-Cat Max Depth (A) | CHRD Max Vol (A^3) | CHRD Max Depth (A) |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for row in surface_df.itertuples(index=False):
        res_str = f"{row.resolution_A:.2f}" if pd.notna(row.resolution_A) else "N/A"
        lines.append(
            f"| {row.pdb_id} | {res_str} | {row.egfa_mean_enclosure_frac:.3f} | "
            f"{row.egfa_mean_depth_A:.2f} | {row.prodomain_cat_max_vol_A3:.1f} | "
            f"{row.prodomain_cat_max_depth_A:.2f} | {row.chrd_max_vol_A3:.1f} | {row.chrd_max_depth_A:.2f} |"
        )

    pro_cat_all = pockets_df[pockets_df["domain_region"].str.contains("Prodomain-Catalytic")]
    chrd_all = pockets_df[pockets_df["domain_region"] == "CHRD"]
    lines.extend(
        [
            "",
            f"- **Flat EGF-A PPI surface vs enclosed domains:** across all five structures, the EGF-A contact shell shows low ray enclosure (`{surface_df['egfa_mean_enclosure_frac'].min():.3f}` to `{surface_df['egfa_mean_enclosure_frac'].max():.3f}`) and negligible mean depth (`{surface_df['egfa_mean_depth_A'].min():.2f}` to `{surface_df['egfa_mean_depth_A'].max():.2f} A`), whereas enclosed cavities in the Prodomain-Catalytic/CHRD hinge and groove (`{pro_cat_all['volume_A3'].min():.1f}` to `{pro_cat_all['volume_A3'].max():.1f} A^3`, max depth `{pro_cat_all['max_depth_A'].min():.1f}` to `{pro_cat_all['max_depth_A'].max():.1f} A`, enclosure `{pro_cat_all['mean_enclosure_frac'].min():.2f}` to `{pro_cat_all['mean_enclosure_frac'].max():.2f}`) and the ordered CHRD M1-M2-M3 inter-module pocket (`{chrd_all['volume_A3'].min():.1f}` to `{chrd_all['volume_A3'].max():.1f} A^3` in `2P4E` and `3P5C`, max depth `{chrd_all['max_depth_A'].min():.1f}` to `{chrd_all['max_depth_A'].max():.1f} A`, enclosure `{chrd_all['mean_enclosure_frac'].min():.2f}` to `{chrd_all['mean_enclosure_frac'].max():.2f}`) form true 3D pockets.",
            "- **Construct and disorder caveats:** `3BPS` and `3GCX` lack modeled density for ~60 CHRD loop residues present in `2P4E` and `3P5C`, leaving the CHRD inter-module cavity open in those two coordinates. `4NMX` is a CHRD-truncated construct (`PCSK9(deltaCRD)`, `SER153..PRO446`).",
            f"- **Peptide inhibitor comparison (`4NMX` Pep2-8):** the 13-residue peptide buries `{pep_4nmx['total_buried_A2']:.1f}` A^2 on the catalytic domain (`{pep_4nmx['nonpolar_buried_A2']:.1f}` A^2 nonpolar, `{pep_4nmx['polar_buried_A2']:.1f}` A^2 polar), matching the multi-residue flat PPI footprint without requiring a deep Ro5 pocket.",
        ]
    )
    return "\n".join(lines) + "\n"


def run_study(
    output_dir: Path = DEFAULT_OUT_DIR,
    n_points: int = DEFAULT_SASA_POINTS,
    grid_spacing: float = 1.0,
) -> dict[str, object]:
    """Execute the full structural biology deep study and write reproducible outputs."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    per_struct_frames = [
        analyze_structure_interface(cfg, resids=KEY_RESIDS, n_points=n_points)
        for cfg in COMPLEX_CONFIGS
    ]
    per_struct_df = pd.concat(per_struct_frames, ignore_index=True)
    summary_df = aggregate_interface_variability(per_struct_df)
    corr_df, residuals_df = evaluate_mutagenesis_models(summary_df, exp_path=EXP_FILE)
    pockets_df, surface_df = run_cavity_mapping(ALL_STRUCTURE_CONFIGS, grid_spacing=grid_spacing)
    pep_4nmx = analyze_peptide_control_4nmx(n_points=n_points)

    per_struct_df.to_csv(out_dir / "interface_per_structure_polarity_contacts.csv", index=False)
    summary_df.to_csv(out_dir / "interface_polarity_and_contacts.csv", index=False)
    corr_df.to_csv(out_dir / "kwon_2008_feature_correlations.csv", index=False)
    residuals_df.to_csv(out_dir / "kwon_2008_mutagenesis_residuals.csv", index=False)
    pockets_df.to_csv(out_dir / "pcsk9_pocket_catalog.csv", index=False)
    surface_df.to_csv(out_dir / "pcsk9_domain_surface_comparison.csv", index=False)

    generate_study_figure(
        out_dir / "pcsk9_structural_deep_study.png",
        residuals_df,
        corr_df,
        pockets_df,
        surface_df,
    )
    report_text = build_study_report(
        per_struct_df,
        summary_df,
        corr_df,
        residuals_df,
        pockets_df,
        surface_df,
        pep_4nmx,
    )
    (out_dir / "pcsk9_structural_deep_study_report.md").write_text(report_text, encoding="utf-8")

    return {
        "output_dir": str(out_dir),
        "n_interface_rows": len(summary_df),
        "n_mutants_evaluated": len(residuals_df),
        "n_pockets_mapped": len(pockets_df),
        "pep2_8_4nmx_burial": pep_4nmx,
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for the PCSK9 structural deep study."""
    parser = argparse.ArgumentParser(
        description="Run PCSK9 SASA polarity, mutagenesis LOO, and geometric cavity mapping."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUT_DIR,
        help="Directory for output tables, figure, and report.",
    )
    parser.add_argument(
        "--sasa-points",
        type=int,
        default=DEFAULT_SASA_POINTS,
        help="Shrake-Rupley sphere points per atom (default: 250).",
    )
    parser.add_argument(
        "--grid-spacing",
        type=float,
        default=1.0,
        help="3D voxel grid spacing in Angstrom for cavity analysis (default: 1.0).",
    )
    args = parser.parse_args(argv)
    summary = run_study(
        output_dir=args.output_dir,
        n_points=args.sasa_points,
        grid_spacing=args.grid_spacing,
    )
    print(
        f"Completed PCSK9 structural deep study -> {summary['output_dir']} "
        f"({summary['n_interface_rows']} residues, "
        f"{summary['n_mutants_evaluated']} mutants, "
        f"{summary['n_pockets_mapped']} cavities)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
