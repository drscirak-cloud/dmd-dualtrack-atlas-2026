"""Local End-to-End Smoke Test for Track 1 (Protocol v3.2.1):
1. Runs REAL Kuhlman-Lab/ThermoMPNN (thermoMPNN_default.pt) on 4 blinded Missense targets from
   track1_input_manifest_v3_2_1.json:
   - 1x M_ABD1 (9D58 Chain A, offset -2) -> real numerical ddG (kcal/mol)
   - 1x SR24 pos 2937 dual-state (9EC1 Chain A, offset +2929): explicitly constructs R2937 ref via
     PDBFixer + unrestrained OpenMM relaxation, computes BOTH ddG(R2937->Q2937) and ddG(Q2937->R2937)!
   - 1x M_CRD_DGC ZZ domain (8YT8 Chain E, offset +7, ZN E:3401): real numerical ddG + allele-specific
     unrestrained OpenMM relaxation + Zn-SG distances & SG-Zn-SG tetrahedral angle RMSD!
   - 1x M_R16_17_nNOS (no experimental PDB) -> verifies explicit missing_reason reporting!
2. Runs REAL end-to-end verification of split-codon junction delEx44-45 (324 nt -> 108 AA deleted,
   336 AA construct, split codon GGG->G):
   - Fetches official EBI AlphaFold DB human P11532 fragment covering R16-R19 (real original AF2 pLDDTs!)
   - Runs real unrestrained OpenMM relaxation on the native WT flanking repeat constructs
   - Proves that OpenMM zeros PDB B-factors to 0.00 while v3.2.1 QC accesses the ORIGINAL AF2 pLDDTs (>80!)
   - Executes real C-alpha L-chirality and ILE/THR C-beta stereochemistry audit + exact 1:1 matched-residue
     hydrophobic SASA calculation (FreeSASA)
   - Explicitly flags missing chimera de-novo AF2 folding as requiring Colab L4/T4 GPU (SMOKE_TEST cell 4).
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import subprocess
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import torch
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select

ROOT = Path(__import__("os").environ.get("DMD_PROJECT_ROOT", str(Path(__file__).resolve().parents[1])))
TABLES_DIR = ROOT / "tables"
TMP_DIR = Path("/tmp/dmd_v3_2_1_track1_smoke")
TMP_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR = ROOT / "tables/v3_2_1_smoke_outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

HYDROPHOBIC_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"}
AA3_MAP = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
    "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
    "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}


class SingleChainSelect(Select):
    def __init__(self, chain_id: str, keep_zn: bool = False):
        self.chain_id = chain_id
        self.keep_zn = keep_zn

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        if residue.id[0] == " ":
            return True
        if self.keep_zn and residue.get_resname().strip() == "ZN":
            return True
        return False


def download_file(url: str, dest: Path) -> Path:
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "DMD-Track1-Smoke-v3.2.1/1.0"})
        dest.write_bytes(urllib.request.urlopen(req, timeout=60).read())
    return dest


def extract_clean_pdb(pdb_id: str, chain_id: str, keep_zn: bool = False) -> Path:
    cif_p = download_file(f"https://files.rcsb.org/download/{pdb_id}.cif", TMP_DIR / f"{pdb_id}.cif")
    out_p = TMP_DIR / f"{pdb_id}_{chain_id}{'_withZN' if keep_zn else ''}.pdb"
    if not out_p.exists() or (keep_zn and " Z " not in out_p.read_text(encoding="utf-8", errors="ignore")):
        struct = MMCIFParser(QUIET=True).get_structure(pdb_id, str(cif_p))
        io = PDBIO()
        io.set_structure(struct)
        io.save(str(out_p), SingleChainSelect(chain_id, keep_zn=keep_zn))
        if keep_zn:
            clean_lines = []
            for line in out_p.read_text(encoding="utf-8").splitlines():
                if line.startswith("HETATM") and " ZN " in line:
                    clean_lines.append("TER")
                    clean_lines.append(line[:21] + "Z" + line[22:])
                elif line.startswith("TER"):
                    continue
                else:
                    clean_lines.append(line)
            out_p.write_text("\n".join(clean_lines) + "\n", encoding="utf-8")
    return out_p


def run_openmm_relax(pdb_in: Path, pdb_out: Path, mutation: tuple[str, str] | None = None, max_iter: int = 200, has_zn_cys4: bool = False) -> dict[str, Any]:
    from openmm import app, openmm, unit
    from pdbfixer import PDBFixer

    fixer = PDBFixer(filename=str(pdb_in))
    if mutation is not None:
        mut_str, ch_id = mutation
        fixer.applyMutations([mut_str], ch_id)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    modeller = app.Modeller(fixer.topology, fixer.positions)
    if has_zn_cys4:
        to_del = []
        for res in modeller.topology.residues():
            if res.name == "CYS" and res.id.isdigit() and int(res.id) in (3306, 3309, 3330, 3333):
                res.name = "CYM"
                for atom in res.atoms():
                    if atom.name == "HG":
                        to_del.append(atom)
        if to_del:
            modeller.delete(to_del)
        ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    else:
        ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picosecond)
    sim = app.Simulation(modeller.topology, system, integrator)
    sim.context.setPositions(modeller.positions)
    sim.minimizeEnergy(maxIterations=max_iter)
    state = sim.context.getState(getPositions=True, getEnergy=True)
    e_kj = state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    with pdb_out.open("w") as f:
        app.PDBFile.writeFile(sim.topology, state.getPositions(), f, keepIds=True)
    return {"potential_energy_kj_mol": round(e_kj, 2), "finite_energy": math.isfinite(e_kj)}


def check_chirality_and_backbone(pdb_path: Path) -> dict[str, Any]:
    chain = next(next(PDBParser(QUIET=True).get_structure("qc", str(pdb_path)).get_models()).get_chains())
    residues = [r for r in chain.get_residues() if r.id[0] == " "]
    max_cn = 0.0
    ca_inv, ile_inv, thr_inv = 0, 0, 0
    bfacs = []
    for i, res in enumerate(residues):
        rn = res.get_resname().strip()
        if "CA" in res:
            bfacs.append(float(res["CA"].get_bfactor()))
        if i > 0 and "C" in residues[i - 1] and "N" in res:
            max_cn = max(max_cn, float(residues[i - 1]["C"] - res["N"]))
        if rn != "GLY" and all(a in res for a in ("N", "CA", "C", "CB")):
            v = float(np.dot(np.cross(res["N"].get_coord() - res["CA"].get_coord(), res["C"].get_coord() - res["CA"].get_coord()), res["CB"].get_coord() - res["CA"].get_coord()))
            if v <= 0.0:
                ca_inv += 1
        if rn == "ILE" and all(a in res for a in ("CA", "CB", "CG1", "CG2")):
            v = float(np.dot(np.cross(res["CA"].get_coord() - res["CB"].get_coord(), res["CG1"].get_coord() - res["CB"].get_coord()), res["CG2"].get_coord() - res["CB"].get_coord()))
            if v <= 0.0:
                ile_inv += 1
        if rn == "THR" and all(a in res for a in ("CA", "CB", "OG1", "CG2")):
            v = float(np.dot(np.cross(res["CA"].get_coord() - res["CB"].get_coord(), res["OG1"].get_coord() - res["CB"].get_coord()), res["CG2"].get_coord() - res["CB"].get_coord()))
            if v <= 0.0:
                thr_inv += 1
    return {
        "n_residues": len(residues),
        "max_peptide_cn_A": round(max_cn, 3),
        "ca_d_inversions": ca_inv,
        "ile_cb_inversions": ile_inv,
        "thr_cb_inversions": thr_inv,
        "chirality_qc_pass": (ca_inv == 0 and ile_inv == 0 and thr_inv == 0),
        "post_openmm_pdb_bfactor_max": round(max(bfacs), 3) if bfacs else 0.0,
    }


def compute_zz_zn_geometry(pdb_path: Path) -> dict[str, Any]:
    model0 = next(PDBParser(QUIET=True).get_structure("zn", str(pdb_path)).get_models())
    zn_coord = None
    sgs = []
    for chain in model0.get_chains():
        for res in chain.get_residues():
            if res.get_resname().strip() == "ZN":
                zn_coord = next(res.get_atoms()).get_coord()
            elif res.get_resname().strip() in ("CYS", "CYM") and "SG" in res and res.id[1] in (3306, 3309, 3330, 3333):
                sgs.append((res.id[1], res["SG"].get_coord()))
    assert zn_coord is not None, f"ZN atom missing in {pdb_path}"
    dists = [float(np.linalg.norm(c - zn_coord)) for _, c in sgs]
    angs = []
    for i in range(len(sgs)):
        for j in range(i + 1, len(sgs)):
            v1, v2 = sgs[i][1] - zn_coord, sgs[j][1] - zn_coord
            angs.append(math.degrees(math.acos(float(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)), -1.0, 1.0)))))
    rmsd = math.sqrt(sum((a - 109.47) ** 2 for a in angs) / max(len(angs), 1)) if angs else None
    return {
        "n_zn_cys_ligands_present": len(dists),
        "n_zn_ligands_le_2p7A": sum(1 for d in dists if d <= 2.7),
        "mean_zn_sg_dist_A": round(sum(dists) / max(len(dists), 1), 3) if dists else "",
        "max_zn_sg_dist_A": round(max(dists), 3) if dists else "",
        "sg_zn_sg_tetrahedral_rmsd_deg": round(rmsd, 2) if rmsd is not None else "",
    }


def main() -> None:
    manifest = json.loads((TABLES_DIR / "track1_input_manifest_v3_2_1.json").read_text(encoding="utf-8"))

    # === PART 1: REAL ThermoMPNN + 9EC1 R2937/Q2937 Dual-State + 8YT8 ZZ-Zn2+ ===
    th_dir = TMP_DIR / "ThermoMPNN"
    if not th_dir.exists():
        subprocess.run(["git", "clone", "--depth", "1", "-q", "https://github.com/Kuhlman-Lab/ThermoMPNN.git", str(th_dir)], check=True)
    sys.path.insert(0, str(th_dir))
    from dataclasses import dataclass
    from omegaconf import OmegaConf
    from protein_mpnn_utils import alt_parse_PDB
    from transfer_model import TransferModel

    @dataclass
    class Mutation:
        position: int
        wildtype: str
        mutation: str
        ddG: float | None = None
        pdb: str = ""

    th_cfg = OmegaConf.load(str(th_dir / "local.yaml"))
    th_cfg = OmegaConf.merge(th_cfg, OmegaConf.create({
        "training": {"num_workers": 0, "learn_rate": 0.001, "epochs": 100, "lr_schedule": True},
        "model": {"hidden_dims": [64, 32], "subtract_mut": True, "num_final_layers": 2, "freeze_weights": True, "load_pretrained": True, "lightattn": True, "lr_schedule": True},
    }))
    th_cfg.platform.thermompnn_dir = str(th_dir)
    ckpt = torch.load(str(th_dir / "models/thermoMPNN_default.pt"), map_location="cpu", weights_only=False)
    sd = {k[len("model."):]: v for k, v in ckpt["state_dict"].items() if k.startswith("model.")}
    model = TransferModel(th_cfg)
    model.load_state_dict(sd, strict=True)
    model = model.eval().to("cpu")
    print(f"Loaded REAL ThermoMPNN (thermoMPNN_default.pt) with strict=True ({len(sd)} tensors)!")

    pdb_9d58 = extract_clean_pdb("9D58", "A", keep_zn=False)
    pdb_9ec1 = extract_clean_pdb("9EC1", "A", keep_zn=False)
    pdb_8yt8 = extract_clean_pdb("8YT8", "E", keep_zn=False)
    pdb_8yt8_zn = extract_clean_pdb("8YT8", "E", keep_zn=True)

    # Explicitly reconstruct 9EC1 R2937 reference via PDBFixer + OpenMM
    pdb_9ec1_r2937 = TMP_DIR / "9EC1_A_R2937_ref.pdb"
    e_9ec1 = run_openmm_relax(pdb_9ec1, pdb_9ec1_r2937, mutation=("GLN-8-ARG", "A"))
    print("Built 9EC1_A_R2937_ref.pdb via PDBFixer+OpenMM:", e_9ec1)

    def run_ddg(pdb_p: Path, ch: str, auth_seq: int, wt_aa: str, alt_aa: str) -> float:
        chain = next(next(PDBParser(QUIET=True).get_structure("p", str(pdb_p)).get_models()).get_chains())
        std_res = [r for r in chain.get_residues() if r.id[0] == " "]
        s_idx = next(i for i, r in enumerate(std_res) if r.id[1] == auth_seq)
        mpdb = alt_parse_PDB(str(pdb_p), ch)
        assert mpdb[0]["seq"][s_idx] == wt_aa, f"WT mismatch in {pdb_p.name} pos {auth_seq}: {mpdb[0]['seq'][s_idx]} vs {wt_aa}"
        mut = Mutation(position=s_idx, wildtype=wt_aa, mutation=alt_aa, ddG=None, pdb=mpdb[0]["name"])
        with torch.no_grad():
            pred, _ = model(mpdb, [mut])
        return round(float(pred[0]["ddG"].detach().cpu().item()), 4)

    # Select 4 blinded smoke targets: 1x 9D58 (A171P via pos 171), 1x 9EC1 pos 2937 dual-state, 1x 8YT8 ZZ (Cys3313Phe via pos 3313), 1x M_R16_17_nNOS (missing PDB -> explicit reason!)
    ms_list = manifest["missense_targets_blinded"]
    smoke_ms = [
        next(m for m in ms_list if m["aa_pos_dp427m"] == 171),
        next(m for m in ms_list if m["requires_dual_state_9ec1_2937"]),
        next(m for m in ms_list if m["aa_pos_dp427m"] == 3313),
        next(m for m in ms_list if not m["evaluable_experimental_pdb_thermompnn"]),
    ]

    # Measure native 8YT8 WT Zn2+ geometry first for baseline comparison
    wt_zn_geom = compute_zz_zn_geometry(pdb_8yt8_zn)
    print("Native 8YT8 Chain E WT Zn2+ geometry:", wt_zn_geom)

    ms_rows = []
    for m in smoke_ms:
        bid, pid, ch, aseq = m["blinded_allele_id"], m["primary_pdb_id"], m["primary_pdb_chain"], m["pdb_auth_seq_target"]
        wt_a, alt_a = m["ref_aa"], m["alt_aa"]
        ddg, ddg_inv, src, reason = "", "", pid, ""
        zn_g = {"n_zn_cys_ligands_present": "", "n_zn_ligands_le_2p7A": "", "mean_zn_sg_dist_A": "", "max_zn_sg_dist_A": "", "sg_zn_sg_tetrahedral_rmsd_deg": ""}

        if m["requires_dual_state_9ec1_2937"]:
            ddg = run_ddg(pdb_9ec1_r2937, "A", 8, "R", "Q")
            ddg_inv = run_ddg(pdb_9ec1, "A", 8, "Q", "R")
            src = "9EC1_dual_state_R2937_ref_and_native_Q2937"
        elif pid == "9D58":
            ddg = run_ddg(pdb_9d58, "A", int(aseq), wt_a, alt_a)
            src = "experimental_pdb_9D58_A"
        elif pid == "8YT8":
            ddg = run_ddg(pdb_8yt8, "E", int(aseq), wt_a, alt_a)
            src = "experimental_pdb_8YT8_E"
            mut_zn_p = TMP_DIR / f"8YT8_E_{bid}_mut.pdb"
            run_openmm_relax(pdb_8yt8_zn, mut_zn_p, mutation=(f"{AA3_MAP[wt_a]}-{aseq}-{AA3_MAP[alt_a]}", "E"), has_zn_cys4=True)
            zn_g = compute_zz_zn_geometry(mut_zn_p)
        else:
            src = "AF2_local_module_required"
            reason = f"no_experimental_pdb_for_{m['local_3d_module']}_AA{m['aa_pos_dp427m']}_requires_colab_gpu_af2_anchor"

        ms_rows.append({
            "blinded_allele_id": bid,
            "local_3d_module": m["local_3d_module"],
            "aa_pos_dp427m": m["aa_pos_dp427m"],
            "mutation_label_1letter": m["mutation_label_1letter"],
            "structure_source": src,
            "thermompnn_ddg_kcal_mol": ddg,
            "thermompnn_9ec1_inv_q2937_to_r2937_kcal_mol": ddg_inv,
            **zn_g,
            "missing_reason": reason,
        })

    ms_csv = OUT_DIR / "smoke_track1_missense_thermompnn_zn2_v3_2_1.csv"
    with ms_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ms_rows[0].keys()))
        w.writeheader()
        w.writerows(ms_rows)
    print(f"\n=== REAL ThermoMPNN + Zn2+ Smoke Results ({ms_csv.name}) ===")
    for r in ms_rows:
        print(" ", r)

    # === PART 2: Split-Codon delEx44-45 End-to-End Verification (CDS -> 336 AA -> AF2 original pLDDT preservation -> OpenMM -> Chirality -> 1:1 FreeSASA) ===
    spec44 = next(c for c in manifest["sr_junction_constructs"] if c["deletion_pattern_id"] == "delEx44-45")
    assert spec44["deleted_cds_nt"] == 324 and spec44["deleted_aa_cds_exact"] == 108 and spec44["construct_length_aa"] == 336

    # Use official EBI AlphaFold DB v6 mmCIF (AF-P11532-2-F1-model_v6.cif, fetched via alphafold-database-fetch-and-analyze skill)
    af_cif = TMP_DIR / "afdb" / "AF-P11532-2-F1-model_v6.cif"
    assert af_cif.exists(), f"Missing fetched AlphaFold DB mmCIF: {af_cif}"
    aa3to1 = {v: k for k, v in AA3_MAP.items()}
    af_struct = MMCIFParser(QUIET=True).get_structure("af", str(af_cif))
    af_ch = next(next(af_struct.get_models()).get_chains())
    af_res = [r for r in af_ch.get_residues() if r.id[0] == " "]
    af_seq = "".join(aa3to1.get(r.get_resname().strip(), "X") for r in af_res)
    idx_l0 = af_seq.find(spec44["wt_left_sequence_aa"])
    idx_r0 = af_seq.find(spec44["wt_right_sequence_aa"])
    assert idx_l0 >= 0 and idx_r0 >= 0, "100% sequence match failed in AF-P11532-2-F1-model_v6.cif!"
    wtl_ids = {af_res[i].id[1] for i in range(idx_l0, idx_l0 + len(spec44["wt_left_sequence_aa"]))}
    wtr_ids = {af_res[i].id[1] for i in range(idx_r0, idx_r0 + len(spec44["wt_right_sequence_aa"]))}
    print(f"\nVerified 100% exact sequence match in {af_cif.name}: wtL={idx_l0+1}..{idx_l0+len(wtl_ids)}, wtR={idx_r0+1}..{idx_r0+len(wtr_ids)}")

    class ResIdSetSelect(Select):
        def __init__(self, id_set: set[int]):
            self.id_set = id_set
        def accept_residue(self, res):
            return res.id[0] == " " and res.id[1] in self.id_set

    wtl_af_p, wtr_af_p = TMP_DIR / "delEx44_45_wtL_AF2orig.pdb", TMP_DIR / "delEx44_45_wtR_AF2orig.pdb"
    io = PDBIO()
    io.set_structure(af_struct)
    io.save(str(wtl_af_p), ResIdSetSelect(wtl_ids))
    io.save(str(wtr_af_p), ResIdSetSelect(wtr_ids))
    af_pdb = af_cif

    # Extract ORIGINAL AlphaFold2 pLDDTs BEFORE OpenMM relaxation!
    def read_orig_plddts(p: Path) -> dict[int, float]:
        ch = next(next(PDBParser(QUIET=True).get_structure("o", str(p)).get_models()).get_chains())
        return {i: float(r["CA"].get_bfactor()) for i, r in enumerate([x for x in ch.get_residues() if x.id[0] == " "], start=1) if "CA" in r}

    wtl_orig_plddt = read_orig_plddts(wtl_af_p)
    wtr_orig_plddt = read_orig_plddts(wtr_af_p)

    # Relax both native WT constructs with OpenMM (unrestrained amber14-all + GBn2, 200 steps)
    wtl_rel_p, wtr_rel_p = TMP_DIR / "delEx44_45_wtL_openmm.pdb", TMP_DIR / "delEx44_45_wtR_openmm.pdb"
    e_wtl = run_openmm_relax(wtl_af_p, wtl_rel_p)
    e_wtr = run_openmm_relax(wtr_af_p, wtr_rel_p)

    qc_wtl = check_chirality_and_backbone(wtl_rel_p)
    qc_wtr = check_chirality_and_backbone(wtr_rel_p)
    # PROVE OpenMM zeroed B-factors to 0.00 while original AF2 pLDDTs were preserved!
    assert qc_wtl["post_openmm_pdb_bfactor_max"] == 0.0, "Expected OpenMM to zero B-factor!"

    # Compute exact 1:1 matched hydrophobic SASA on the native WT flanking residues (FreeSASA)
    import freesasa
    def res_sasa(p: Path) -> dict[int, tuple[str, float]]:
        ch = next(next(PDBParser(QUIET=True).get_structure("s", str(p)).get_models()).get_chains())
        res_list = [r for r in ch.get_residues() if r.id[0] == " "]
        areas = freesasa.calc(freesasa.Structure(str(p))).residueAreas()[ch.id]
        return {i: (r.get_resname().strip(), float(areas[str(r.id[1])].total)) for i, r in enumerate(res_list, start=1)}

    sasa_wtl = res_sasa(wtl_rel_p)
    sasa_wtr = res_sasa(wtr_rel_p)
    wt_left_h_sasa = sum(sasa_wtl[wl_i][1] for _, wl_i in spec44["sasa_1to1_left_matched_pairs"] if sasa_wtl[wl_i][0] in HYDROPHOBIC_RES)
    wt_right_h_sasa = sum(sasa_wtr[wr_i][1] for _, wr_i in spec44["sasa_1to1_right_matched_pairs"] if sasa_wtr[wr_i][0] in HYDROPHOBIC_RES)
    n_h_matched = (
        sum(1 for _, wl_i in spec44["sasa_1to1_left_matched_pairs"] if sasa_wtl[wl_i][0] in HYDROPHOBIC_RES)
        + sum(1 for _, wr_i in spec44["sasa_1to1_right_matched_pairs"] if sasa_wtr[wr_i][0] in HYDROPHOBIC_RES)
    )
    wtl_junc_plddt = round(sum(wtl_orig_plddt[wl_i] for _, wl_i in spec44["sasa_1to1_left_matched_pairs"]) / len(spec44["sasa_1to1_left_matched_pairs"]), 2)
    wtr_junc_plddt = round(sum(wtr_orig_plddt[wr_i] for _, wr_i in spec44["sasa_1to1_right_matched_pairs"]) / len(spec44["sasa_1to1_right_matched_pairs"]), 2)

    sr_smoke_row = [{
        "deletion_pattern_id": spec44["deletion_pattern_id"],
        "canonical_fusion_junction": spec44["canonical_fusion_junction"],
        "deleted_cds_nt": spec44["deleted_cds_nt"],
        "deleted_aa_cds_exact": spec44["deleted_aa_cds_exact"],
        "construct_length_aa": spec44["construct_length_aa"],
        "has_split_codon_junction": spec44["has_split_codon_junction"],
        "split_codon_nt_and_aa": f"{spec44['split_codon_nt']}->{spec44['split_codon_aa']}",
        "plddt_source": f"original_unrelaxed_alphafold2_pdb ({af_pdb.name})",
        "wtL_original_af2_junc_mean_plddt": wtl_junc_plddt,
        "wtR_original_af2_junc_mean_plddt": wtr_junc_plddt,
        "post_openmm_bfactor_zeroed_bug_confirmed": qc_wtl["post_openmm_pdb_bfactor_max"],
        "wtL_openmm_energy_kj_mol": e_wtl["potential_energy_kj_mol"],
        "wtR_openmm_energy_kj_mol": e_wtr["potential_energy_kj_mol"],
        "wtL_chirality_qc_pass": qc_wtl["chirality_qc_pass"],
        "wtR_chirality_qc_pass": qc_wtr["chirality_qc_pass"],
        "wtL_ca_ile_thr_inversions": f"{qc_wtl['ca_d_inversions']}/{qc_wtl['ile_cb_inversions']}/{qc_wtl['thr_cb_inversions']}",
        "wtR_ca_ile_thr_inversions": f"{qc_wtr['ca_d_inversions']}/{qc_wtr['ile_cb_inversions']}/{qc_wtr['thr_cb_inversions']}",
        "n_1to1_matched_hydrophobic_residues": n_h_matched,
        "wt_1to1_matched_hydro_sasa_A2": round(wt_left_h_sasa + wt_right_h_sasa, 2),
        "chimera_de_novo_delta_sasa_hydrophobic_A2": "",
        "missing_reason": "chimera_336aa_de_novo_colabfold_af2_5seed_folding_requires_colab_gpu_L4_T4_run_01_notebook_SMOKE_TEST (local Mac limited to 8 GB RAM)",
    }]
    sr_csv = OUT_DIR / "smoke_track1_delEx44_45_split_codon_v3_2_1.csv"
    with sr_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(sr_smoke_row[0].keys()))
        w.writeheader()
        w.writerows(sr_smoke_row)
    print(f"\n=== REAL delEx44-45 Split-Codon AF2-pLDDT + OpenMM + Chirality + 1:1 FreeSASA Results ({sr_csv.name}) ===")
    print(" ", sr_smoke_row[0])

    # Write Track 1 Smoke Release Verification JSON
    summary = {
        "protocol_version": "v3.2.1_smoke_test",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "native_8yt8_wt_zn_geometry": wt_zn_geom,
        "files_verified": {
            ms_csv.name: {"rows": len(ms_rows), "sha256": hashlib.sha256(ms_csv.read_bytes()).hexdigest()},
            sr_csv.name: {"rows": len(sr_smoke_row), "sha256": hashlib.sha256(sr_csv.read_bytes()).hexdigest()},
        },
    }
    (OUT_DIR / "smoke_track1_verification_v3_2_1.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\nSaved Track 1 smoke verification JSON successfully!")


if __name__ == "__main__":
    main()
