# -*- coding: utf-8 -*-
"""
Created on Wed Oct 28 13:15:12 2026

@author: Carlos Fernandez

BioDock Studio: Protein Parser, Inspector & Docking Prep
v11 — v10 + exportación a GROMACS (topologías proteína/ligando, .mdp, script del flujo completo y
construcción/validación opcional del sistema si GROMACS está instalado).
"""

import base64
import hashlib
import html as html_lib
import importlib.util
import glob
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile
import py3Dmol
import streamlit as st
import streamlit.components.v1 as components
from Bio import PDB
from Bio.SeqUtils import ProtParam
from stmol import showmol
from Bio.PDB import MMCIFParser, PDBIO
import openbabel as ob

# Librerías opcionales para la preparación de docking
try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    HAS_RDKIT = True
except Exception:
    HAS_RDKIT = False
try:
    from openbabel import pybel
    HAS_OB = True
except Exception:
    HAS_OB = False
try:
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    HAS_MEEKO = True
except Exception:
    HAS_MEEKO = False
try:
    from meeko import PDBQTMolecule, RDKitMolCreate
    HAS_MEEKO_READ = True
except Exception:
    HAS_MEEKO_READ = False
HAS_PLIP = HAS_OB and importlib.util.find_spec("plip") is not None
HAS_PDB2PQR = all(importlib.util.find_spec(m) is not None for m in ("pdb2pqr", "propka"))


# --- FUNCIONES AUXILIARES ---

def extract_molecule_name(pdb_text, default_code="PROTEIN"):
    """
    Busca en el texto del PDB las líneas COMPND y extrae el valor del campo MOLECULE.
    """
    if not pdb_text:
        return default_code.upper()
    
    match = re.search(r"COMPND(?:\s+\d+)?\s+MOLECULE:\s*([^;\n]+);?", pdb_text, re.IGNORECASE)
    if match:
        return match.group(1).strip().strip('"\'')
    
    return default_code.upper()


def extract_rcsb_metadata(pdb_text):
    """
    Extrae metadatos detallados de los registros HEADER, TITLE, EXPDTA, JRNL, etc.
    o estimaciones basadas en texto del PDB descargado de RCSB.
    """
    meta = {
        "classification": "Desconocida",
        "organism": "Desconocido",
        "expression_system": "Desconocido",
        "mutations": "Ninguna / No reportadas",
        "method": "Desconocido",
        "resolution": "No aplica / NMR o EM",
        "is_membrane": False,
        "membrane_clues": []
    }
    
    if not pdb_text:
        return meta

    lines = pdb_text.splitlines()
    
    # Método de determinación y resolución
    for line in lines:
        if line.startswith("HEADER"):
            meta["classification"] = line[10:50].strip()
        elif line.startswith("EXPDTA"):
            meta["method"] = line[6:].strip()
        elif line.startswith("REMARK   2 RESOLUTION."):
            res_match = re.search(r"([\d\.]+)\s+ANGSTROMS", line)
            if res_match:
                meta["resolution"] = f"{res_match.group(1)} Å"

    full_text_upper = pdb_text.upper()
    
    # Búsqueda de organismo y sistema de expresión en registros SOURCE / COMPND
    org_found, expr_found, mut_found = [], [], []
    for line in lines:
        if "ORGANISM_SCIENTIFIC:" in line:
            org_found.append(line.split(":")[-1].strip().rstrip(";"))
        if "EXPRESSION_SYSTEM:" in line:
            expr_found.append(line.split(":")[-1].strip().rstrip(";"))
        if "MUTATION:" in line or "MIP:" in line or "MUTAGENESIS" in line:
            mut_found.append(line.strip())

    if org_found:
        meta["organism"] = ", ".join(set(org_found))
    if expr_found:
        meta["expression_system"] = ", ".join(set(expr_found))
    if mut_found:
        meta["mutations"] = " / ".join(set(mut_found[:3])) # Mostrar hasta 3

    # Detección heurística de proteína de membrana
    membrane_keywords = [
        "MEMBRANE", "TRANSMEMBRANE", "G PROTEIN-COUPLED", "GPCR", "CHANNEL", 
        "PUMP", "TRANSPORTER", "INTEGRAL MEMBRANE", "BETA BARREL", "RESPIRATORY CHAIN",
        "PHOTOSYSTEM", "MITOCHONDRIAL", "UPTAKE", "EXCHANGER"
    ]
    
    clues = []
    for kw in membrane_keywords:
        if kw in full_text_upper:
            clues.append(kw)
            
    if clues or "ANTIMICROBIAL" in meta["classification"].upper():
        meta["is_membrane"] = True
        meta["membrane_clues"] = list(set(clues))[:4]

    return meta


def fetch_pdb_from_web(pdb_code):
    if not pdb_code or len(pdb_code.strip()) != 4:
        return None
    code = pdb_code.strip().upper()
    url = f"https://files.rcsb.org/download/{code}.pdb"
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=20) as response:
            text = response.read().decode('utf-8', errors='ignore')
            # Validar que es un PDB real y no un HTML de error
            if "ATOM  " in text or "HEADER" in text:
                return text
            return None
    except Exception as e:
        st.warning(f"Detalle técnico de conexión: {e}")
        return None


# --- AUDITOR DE CONFIANZA IA (BOLTZ-2 / ALPHAFOLD 3) ---

AF_CONF_COLORS = {
    "very_high": "#0053D6",  # > 90 (Azul oscuro)
    "confident": "#65CBF3",  # 70 - 90 (Azul claro)
    "low": "#FFDB13",        # 50 - 70 (Amarillo)
    "very_low": "#FF7D45",   # < 50 (Naranja)
}


def parse_ai_confidence_json(json_text):
    """Extrae métricas de confianza de Boltz-2 (confidence_*.json) o AlphaFold 3 (summary_confidences_*.json)."""
    data = json.loads(json_text)
    out = {}
    for k in ("ptm", "iptm", "complex_plddt", "ligand_iptm", "protein_iptm",
              "ranking_score", "fraction_disordered", "complex_pde", "confidence_score"):
        if k in data and data[k] is not None:
            try:
                out[k] = float(data[k])
            except (TypeError, ValueError):
                pass
    if "chains_ptm" in data and isinstance(data["chains_ptm"], dict):
        chains_map = {}
        for cid, val in data["chains_ptm"].items():
            try:
                chains_map[str(cid)] = float(val)
            except (TypeError, ValueError):
                pass
        out["chains_ptm"] = chains_map
    return out


def format_ic50_from_log10_um(log10_um):
    """Convierte log10(IC50 en uM) de Boltz-2 a una cadena legible (nM, uM, mM)."""
    ic50_um = 10.0 ** float(log10_um)
    if ic50_um < 1e-3:
        return f"{ic50_um * 1e6:.2f} pM"
    if ic50_um < 1.0:
        return f"{ic50_um * 1e3:.2f} nM"
    if ic50_um < 1000.0:
        return f"{ic50_um:.2f} µM"
    return f"{ic50_um / 1000.0:.2f} mM"


def parse_ai_affinity_json(json_text):
    """Extrae métricas de afinidad de Boltz-2 (affinity_*.json) y estima ΔG e IC50."""
    data = json.loads(json_text)
    out = {}

    if "affinity_probability_binary" in data and data["affinity_probability_binary"] is not None:
        out["prob_binary"] = float(data["affinity_probability_binary"])

    if "affinity_pred_value" in data and data["affinity_pred_value"] is not None:
        val = float(data["affinity_pred_value"])
        out["pred_value"] = val
        out["dg_kcal"] = (6.0 - val) * 1.364
        out["ic50_str"] = format_ic50_from_log10_um(val)

    # Capturar predicciones individuales del ensamble (affinity_pred_value1, 2, ...)
    sub_vals = []
    sub_probs = []
    for k in sorted(data.keys()):
        if re.fullmatch(r"affinity_pred_value\d+", k) and data[k] is not None:
            sub_vals.append((k, float(data[k])))
        elif re.fullmatch(r"affinity_probability_binary\d+", k) and data[k] is not None:
            sub_probs.append((k, float(data[k])))

    if sub_vals:
        out["ensemble_values"] = sub_vals
    if sub_probs:
        out["ensemble_probs"] = sub_probs

    return out


def normalize_resnames_map(
    raw_names: list[str],
    reserved_names: set[str] | list[str] | tuple[str, ...] | None = None,
    explicit_map: dict[str, str] | None = None,
) -> tuple[dict[str, str], dict[str, str]]:
    """
    Asigna códigos únicos de hasta 3 caracteres sin colisiones para nombres
    no convencionales (>3 chars) o repetidos.
    Devuelve: (raw_to_short, short_to_raw)
    """
    raw_to_short: dict[str, str] = {}
    short_to_raw: dict[str, str] = {}
    reserved_set: set[str] = {
        str(x).strip().upper() for x in (reserved_names or ()) if str(x).strip()
    }
    used_short: set[str] = set(reserved_set)

    # 1) Aplicar primero las asignaciones explícitas si se proporcionan
    if explicit_map:
        for raw_key, exp_val in explicit_map.items():
            r = str(raw_key).strip()
            s = re.sub(r"[^A-Z0-9]", "", str(exp_val or "").strip().upper())[:3]
            if not r or not s or r in raw_to_short:
                continue
            if s not in used_short:
                raw_to_short[r] = s
                short_to_raw[s] = r
                used_short.add(s)

    # 2) Completar el resto de nombres evitando colisiones
    for raw in raw_names:
        r = str(raw).strip()
        if not r or r in raw_to_short:
            continue

        r_upper = r.upper()
        if len(r_upper) <= 3 and r_upper not in used_short:
            short = r_upper
        else:
            # Ejemplo: LIG1 -> LG1, LIG2 -> LG2, UNL1 -> UL1
            base = (r_upper[:2] + r_upper[-1]) if len(r_upper) >= 4 else r_upper[:3]
            base = re.sub(r"[^A-Z0-9]", "", base)[:3] or "LGX"
            short = base
            if short in used_short:
                # Reemplazar último carácter por dígito 1..9 para evitar colisión
                prefix = base[:2]
                for idx in range(1, 10):
                    cand = f"{prefix}{idx}"
                    if cand not in used_short:
                        short = cand
                        break

        raw_to_short[r] = short
        short_to_raw[short] = r
        used_short.add(short)

    return raw_to_short, short_to_raw


def cif_to_clean_pdb_str(
    cif_text: str,
    overrides: dict[str, str] | None = None,
) -> tuple[str, dict[str, str], dict[str, str]]:
    """
    Convierte mmCIF a PDB alineado y normaliza nombres >3 chars sin colisiones.
    Si se pasan overrides (p. ej. {"LIG1": "PQQ", "LIG2": "LA3"} o {"LIG1": "LG1"}),
    los respeta asegurando <=3 caracteres.
    """
    overrides = overrides or {}
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("model", io.StringIO(cif_text))

    # Detectar nombres de residuos > 3 caracteres en orden de aparición
    long_names: list[str] = []
    for model in structure:
        for chain in model:
            for residue in chain:
                rn = residue.resname.strip()
                if len(rn) > 3 and rn not in long_names:
                    long_names.append(rn)

    raw_to_short, short_to_raw = normalize_resnames_map(long_names)

    # Aplicar overrides explícitos si existen
    for raw_k, custom_v in overrides.items():
        clean_v = re.sub(r"[^A-Za-z0-9]", "", custom_v.strip().upper())[:3]
        if clean_v:
            raw_to_short[raw_k.strip()] = clean_v
            short_to_raw[clean_v] = raw_k.strip()

    # Renombrar residuos en la estructura manteniendo cadena y número de residuo
    for model in structure:
        for chain in model:
            for residue in chain:
                rn = residue.resname.strip()
                if rn in raw_to_short:
                    residue.resname = raw_to_short[rn]
                elif len(rn) > 3:
                    residue.resname = rn[:3]

    out_io = io.StringIO()
    pdb_io = PDBIO()
    pdb_io.set_structure(structure)
    pdb_io.save(out_io)
    return out_io.getvalue(), raw_to_short, short_to_raw


def detect_is_plddt(raw_text: str, pdb_text: str = "") -> bool:
    """Detecta si B-factor contiene pLDDT (0-100, mayor = mejor) o Factor B clásico (Å², menor = más rígido)."""
    combined_upper = (raw_text[:25000] + "\n" + raw_text[-15000:]).upper()
    if any(tag in combined_upper for tag in ("_MA_QA_METRIC", "PLDDT", "BOLTZ", "ALPHAFOLD", "CHAI-1", "ESMFOLD")):
        return True
    if "_EXPTL.METHOD" in combined_upper or "EXPDTA    X-RAY" in combined_upper or "EXPDTA    ELECTRON" in combined_upper:
        return False

    # Analizar los B-factors ya normalizados en el PDB convertido (o en el PDB original)
    target_pdb = pdb_text if pdb_text else raw_text
    b_vals = []
    for line in target_pdb.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 66:
            try:
                b_vals.append(float(line[60:66]))
            except ValueError:
                pass
    if not b_vals:
        return False

    max_b = max(b_vals)
    min_b = min(b_vals)
    # Si todos están en [0, 100] (o [0, 1]) y >70% son > 50 (o <= 1.0), es pLDDT
    if 0.0 <= min_b and max_b <= 100.0:
        high_conf = sum(1 for v in b_vals if v > 50.0) / len(b_vals)
        if high_conf > 0.70 or max_b <= 1.0:
            return True
    return False


def load_ai_structure_and_plddt(filename, raw_bytes):
    """
    Lee un modelo .pdb o .cif de Boltz-2 / AlphaFold 3.
    Extrae y sanea únicamente el bloque _atom_site del mmCIF antes de MMCIFParser
    para evitar errores como 'invalid literal for int() with base 10: C'.
    Devuelve: (pdb_text_normalizado, resumen_plddt_dict)
    """
    import string

    ext = filename.rsplit(".", 1)[-1].lower() if "." in filename else "pdb"
    text = raw_bytes.decode("utf-8", errors="ignore")

    if ext in ("cif", "mmcif"):
        lines = text.splitlines()
        cleaned_lines = ["data_ai_model", "loop_"]
        headers = []
        in_atom_site = False
        chain_map_cif = {}
        valid_chars = list(string.ascii_uppercase + string.digits)
        used_cids = set()

        int_cols = {
            "_atom_site.id",
            "_atom_site.label_seq_id",
            "_atom_site.auth_seq_id",
            "_atom_site.pdbx_PDB_model_num",
            "_atom_site.label_entity_id",
        }
        float_cols = {
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.occupancy",
            "_atom_site.B_iso_or_equiv",
        }

        seq_counter = 1000
        comp_map_cif = {}
        name_map_cif = {}
        used_comp_names = set()

        for line in lines:
            stripped = line.strip()
            if stripped.startswith("_atom_site."):
                in_atom_site = True
                col_name = stripped.split()[0]
                headers.append(col_name)
                cleaned_lines.append(col_name)
                continue

            if in_atom_site:
                if (
                    not stripped
                    or stripped.startswith("#")
                    or stripped.startswith("_")
                    or stripped.startswith("loop_")
                    or stripped.startswith("data_")
                ):
                    in_atom_site = False
                    continue

                parts = stripped.split()
                if len(parts) == len(headers):
                    # Detectar si es HETATM para darle un resseq único si viene con '.' o '1' compartido
                    rec_group = "ATOM"
                    if "_atom_site.group_PDB" in headers:
                        rec_group = parts[headers.index("_atom_site.group_PDB")].strip("'\"")

                    asym_raw = ""
                    if "_atom_site.auth_asym_id" in headers:
                        asym_raw = parts[headers.index("_atom_site.auth_asym_id")].strip("'\"")
                    elif "_atom_site.label_asym_id" in headers:
                        asym_raw = parts[headers.index("_atom_site.label_asym_id")].strip("'\"")

                    comp_raw = ""
                    if "_atom_site.label_comp_id" in headers:
                        comp_raw = parts[headers.index("_atom_site.label_comp_id")].strip("'\"")
                    elif "_atom_site.auth_comp_id" in headers:
                        comp_raw = parts[headers.index("_atom_site.auth_comp_id")].strip("'\"")

                    # Asignar un número de residuo único por cada (cadena, comp_id) no estándar
                    if rec_group == "HETATM":
                        het_key = (asym_raw, comp_raw)
                        if het_key not in comp_map_cif:
                            seq_counter += 1
                            comp_map_cif[het_key] = str(seq_counter)
                        unique_het_seq = comp_map_cif[het_key]
                    else:
                        unique_het_seq = None

                    for idx, col in enumerate(headers):
                        val = parts[idx].strip("'\"")
                        if col in int_cols:
                            if unique_het_seq is not None and col in ("_atom_site.label_seq_id", "_atom_site.auth_seq_id"):
                                parts[idx] = unique_het_seq
                            elif not val.lstrip("-").isdigit():
                                parts[idx] = "1"
                        elif col in float_cols:
                            try:
                                float(val)
                            except ValueError:
                                parts[idx] = "1.0" if "occupancy" in col else "0.0"
                        elif col in ("_atom_site.label_comp_id", "_atom_site.auth_comp_id"):
                            raw_comp = val.upper()
                            if raw_comp not in name_map_cif:
                                if len(raw_comp) <= 3 and raw_comp not in used_comp_names:
                                    short_v = raw_comp
                                else:
                                    m_num = re.match(r"^([A-Za-z]{2})[A-Za-z]*(\d+)$", raw_comp)
                                    cand = (f"{m_num.group(1)}{m_num.group(2)}"[:3] if m_num else raw_comp[:3]).upper()
                                    if cand in used_comp_names:
                                        prefix_c = cand[:2] if len(cand) >= 2 else "LG"
                                        cand = next(
                                            f"{prefix_c}{n}" for n in range(1, 10)
                                            if f"{prefix_c}{n}" not in used_comp_names
                                        )
                                    short_v = cand
                                used_comp_names.add(short_v)
                                name_map_cif[raw_comp] = short_v
                            parts[idx] = name_map_cif[raw_comp]
                        elif col in ("_atom_site.auth_asym_id", "_atom_site.label_asym_id"):
                            if val not in chain_map_cif:
                                if len(val) == 1 and val not in used_cids:
                                    used_cids.add(val)
                                    chain_map_cif[val] = val
                                else:
                                    ch = next((c for c in valid_chars if c not in used_cids), "Z")
                                    used_cids.add(ch)
                                    chain_map_cif[val] = ch
                            parts[idx] = chain_map_cif[val]
                    cleaned_lines.append(" ".join(parts))

        if not headers:
            raise ValueError("El archivo mmCIF no contiene una tabla _atom_site válida.")

        clean_cif_text = "\n".join(cleaned_lines) + "\n"
        parser = PDB.MMCIFParser(QUIET=True)
        structure = parser.get_structure("ai_model", io.StringIO(clean_cif_text))
    else:
        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure("ai_model", io.StringIO(text))

    for model_item in structure:
        for chain in model_item:
            for residue in chain:
                rname = residue.resname.strip()
                if len(rname) > 3:
                    residue.resname = rname[:3]

    model = next(iter(structure))

    # --- RECOLECTAR B-FACTORS (pLDDT) Y DETECTAR ESCALA (0-1 vs 0-100) ---
    all_bfactors = [atom.get_bfactor() for atom in model.get_atoms()]
    if not all_bfactors:
        raise ValueError("No se encontraron átomos en el archivo estructural.")

    scale_factor = 100.0 if max(all_bfactors) <= 1.05 else 1.0

    prot_plddts = []
    lig_plddts = []
    ion_plddts = []
    per_chain = {}

    for chain in model:
        c_prot = []
        c_lig = []
        used_resseqs = set()

        for idx, res in enumerate(list(chain), start=1):
            hetflag, resseq, icode = res.id
            if not isinstance(resseq, int) or resseq in used_resseqs or resseq > 9999:
                new_resseq = idx
                while new_resseq in used_resseqs:
                    new_resseq += 1
                res.id = (hetflag, new_resseq, " ")
            used_resseqs.add(res.id[1])

            if is_water(res):
                continue
            atoms = list(res.get_atoms())
            if not atoms:
                continue

            mean_b = sum(a.get_bfactor() * scale_factor for a in atoms) / len(atoms)

            for a in atoms:
                a.set_bfactor(round(a.get_bfactor() * scale_factor, 2))

            if is_amino_acid(res):
                prot_plddts.append(mean_b)
                c_prot.append(mean_b)
            elif is_ion(res):
                ion_plddts.append(mean_b)
            else:
                lig_plddts.append(mean_b)
                c_lig.append((res.get_resname().strip(), res.get_id()[1], round(mean_b, 1)))

        if c_prot or c_lig:
            per_chain[chain.id] = {
                "prot_mean": round(sum(c_prot) / len(c_prot), 1) if c_prot else None,
                "n_res": len(c_prot),
                "ligands": c_lig,
            }

    # --- EXPORTAR A PDB ESTÁNDAR CON B-FACTORS NORMALIZADOS (0-100) ---
    out_buf = io.StringIO()
    io_writer = PDB.PDBIO()
    io_writer.set_structure(structure)
    io_writer.save(out_buf)
    normalized_pdb = out_buf.getvalue()

    n_prot = len(prot_plddts)
    bands = {
        "very_high": round(100.0 * sum(1 for x in prot_plddts if x > 90.0) / n_prot, 1) if n_prot else 0.0,
        "confident": round(100.0 * sum(1 for x in prot_plddts if 70.0 <= x <= 90.0) / n_prot, 1) if n_prot else 0.0,
        "low": round(100.0 * sum(1 for x in prot_plddts if 50.0 <= x < 70.0) / n_prot, 1) if n_prot else 0.0,
        "very_low": round(100.0 * sum(1 for x in prot_plddts if x < 50.0) / n_prot, 1) if n_prot else 0.0,
    }

    summary = {
        "prot_plddt_mean": round(sum(prot_plddts) / n_prot, 1) if n_prot else None,
        "lig_plddt_mean": round(sum(lig_plddts) / len(lig_plddts), 1) if lig_plddts else None,
        "ion_plddt_mean": round(sum(ion_plddts) / len(ion_plddts), 1) if ion_plddts else None,
        "n_prot_res": n_prot,
        "n_lig_res": len(lig_plddts),
        "bands": bands,
        "per_chain": per_chain,
    }
    return normalized_pdb, summary


def build_af_confidence_view(pdb_str, show_ligand=True, spin=False):
    """Visor 3D con la paleta oficial de confianza AlphaFold / Boltz (pLDDT en B-factor)."""
    view = py3Dmol.view(width=700, height=520)
    view.setBackgroundColor("#000000")
    view.addModel(pdb_str, "pdb")

    structure = PDB.PDBParser(QUIET=True).get_structure("v", io.StringIO(pdb_str))
    model = next(iter(structure))

    prot_groups = {col: {} for col in AF_CONF_COLORS.values()}
    lig_groups = {col: {} for col in AF_CONF_COLORS.values()}
    ion_groups = {col: {} for col in AF_CONF_COLORS.values()}

    for chain in model:
        for res in chain:
            if is_water(res):
                continue
            atoms = list(res.get_atoms())
            if not atoms:
                continue
            mean_b = sum(a.get_bfactor() for a in atoms) / len(atoms)
            if mean_b > 90.0:
                col = AF_CONF_COLORS["very_high"]
            elif mean_b >= 70.0:
                col = AF_CONF_COLORS["confident"]
            elif mean_b >= 50.0:
                col = AF_CONF_COLORS["low"]
            else:
                col = AF_CONF_COLORS["very_low"]

            resnum = int(res.get_id()[1])
            if is_amino_acid(res):
                prot_groups[col].setdefault(chain.id, []).append(resnum)
            elif is_ion(res):
                ion_groups[col].setdefault(chain.id, []).append(resnum)
            else:
                lig_groups[col].setdefault(chain.id, []).append(resnum)

    # Limpiar estilos previos
    view.setStyle({"model": 0}, {})

    # 1. Proteína en cartoon coloreada por pLDDT
    for col, by_chain in prot_groups.items():
        for ch, resis in by_chain.items():
            unique_resis = sorted(set(resis))
            if not unique_resis:
                continue
            view.setStyle(
                {"model": 0, "chain": ch, "resi": unique_resis},
                {"cartoon": {"color": col, "arrows": True, "thickness": 0.38}}
            )

    # 2. Ligandos e iones (sin depender de hetflag ni registros CONECT)
    if show_ligand:
        for col, by_chain in lig_groups.items():
            for ch, resis in by_chain.items():
                unique_resis = sorted(set(resis))
                if not unique_resis:
                    continue
                view.setStyle(
                    {"model": 0, "chain": ch, "resi": unique_resis},
                    {
                        "stick": {"colorscheme": "greenCarbon", "radius": 0.25},
                        "sphere": {"colorscheme": "greenCarbon", "radius": 0.34}
                    }
                )
        for col, by_chain in ion_groups.items():
            for ch, resis in by_chain.items():
                unique_resis = sorted(set(resis))
                if not unique_resis:
                    continue
                view.setStyle(
                    {"model": 0, "chain": ch, "resi": unique_resis},
                    {"sphere": {"color": col, "radius": 0.55}}
                )

    view.zoomTo()
    if spin:
        view.spin(True)
    return view


def get_structure_heterogens(pdb_text):
    """Escanea el PDB y devuelve una lista ordenada de nombres de residuos no estándar (HETATM que no son agua)."""
    structure = PDB.PDBParser(QUIET=True).get_structure("het", io.StringIO(pdb_text))
    hets = set()
    for model in structure:
        for chain in model:
            for res in chain:
                if not is_water(res) and not is_amino_acid(res):
                    hets.add(res.get_resname().strip())
    return sorted(list(hets))


def is_water(res):
    return res.get_id()[0] == 'W' or res.get_resname().strip() in WATER_NAMES


def is_amino_acid(res):
    return res.get_resname().strip() in AA_3TO1 and not is_water(res)


def is_ion(res):
    return res.get_resname().strip() in COMMON_IONS and not is_amino_acid(res)


def is_ligand(res, cofactors=()):
    resname = res.get_resname().strip()
    if resname in cofactors:
        return False
    return (not is_water(res)) and (not is_ion(res)) and (not is_amino_acid(res)) \
        and res.get_id()[0].startswith('H_')


# --- ESTRUCTURA SECUNDARIA ---

def parse_ss_records(raw_pdb):
    segments = []
    for line in raw_pdb.splitlines():
        try:
            if line.startswith("HELIX"):
                segments.append(("H", line[19], line[15:18].strip(), int(line[21:25]), line[25].strip(),
                                 line[27:30].strip(), int(line[33:37]), line[37].strip()))
            elif line.startswith("SHEET"):
                segments.append(("E", line[21], line[17:20].strip(), int(line[22:26]), line[26].strip(),
                                 line[28:31].strip(), int(line[33:37]), line[37].strip()))
        except (ValueError, IndexError):
            continue
    return segments


def compute_ss_segments(model):
    segments = []
    for chain in model:
        for pp in PDB.PPBuilder().build_peptides(chain):
            labels = []
            for phi, psi in pp.get_phi_psi_list():
                if phi is None or psi is None:
                    labels.append('C')
                    continue
                phi, psi = math.degrees(phi), math.degrees(psi)
                if -160 < phi < -20 and -120 < psi < 50:
                    labels.append('H')
                elif -180 < phi < -40 and (psi > 90 or psi < -150):
                    labels.append('E')
                else:
                    labels.append('C')

            i = 0
            while i < len(labels):
                j = i
                while j + 1 < len(labels) and labels[j + 1] == labels[i]:
                    j += 1
                min_len = 4 if labels[i] == 'H' else 3
                if labels[i] != 'C' and (j - i + 1) >= min_len:
                    r1, r2 = pp[i], pp[j]
                    segments.append((
                        labels[i], chain.id,
                        r1.get_resname().strip(), r1.get_id()[1], r1.get_id()[2].strip(),
                        r2.get_resname().strip(), r2.get_id()[1], r2.get_id()[2].strip(),
                    ))
                i = j + 1
    return segments


def segments_to_pdb_records(segments):
    lines = []
    h_n = s_n = 0
    for kind, ch, n1, s, ic1, n2, e, ic2 in segments:
        if kind == 'H':
            h_n += 1
            lines.append(
                f"HELIX  {h_n:3d} {h_n:3d} {n1:>3s} {ch:1s} {s:4d}{ic1:1s} "
                f"{n2:>3s} {ch:1s} {e:4d}{ic2:1s} 1"
            )
        else:
            s_n += 1
            lines.append(
                f"SHEET  {s_n:3d}   A 1 {n1:>3s} {ch:1s}{s:4d}{ic1:1s} "
                f"{n2:>3s} {ch:1s}{e:4d}{ic2:1s}  0"
            )
    return "\n".join(lines) + ("\n" if lines else "")


def residue_ss(segments, chain_id, resnum):
    for kind, ch, _, s, _, _, e, _ in segments:
        if ch == chain_id and s <= resnum <= e:
            return kind
    return 'C'


# --- PROCESADO Y FILTRADO ---

@st.cache_data(show_spinner=False)
def get_chain_summary(pdb_text):
    """Devuelve {cadena: nº de aminoácidos} para todas las cadenas del primer modelo."""
    structure = PDB.PDBParser(QUIET=True).get_structure("s", io.StringIO(pdb_text))
    model = next(iter(structure))
    return {chain.id: sum(1 for r in chain if is_amino_acid(r)) for chain in model}


@st.cache_data(show_spinner=False)
def process_pdb_structure(pdb_text, selected_chains, remove_water, remove_ions, retained_heterogens=()):
    selected = set(selected_chains)
    retained_set = set(retained_heterogens)
    structure = PDB.PDBParser(QUIET=True).get_structure("protein_structure", io.StringIO(pdb_text))
    model = next(iter(structure))
    model_id = model.id

    segments = parse_ss_records(pdb_text)
    ss_source = "registros del PDB"
    if not segments:
        segments = compute_ss_segments(model)
        ss_source = "calculada (phi/psi)"
    ss_header = segments_to_pdb_records([s for s in segments if s[1] in selected])

    chains_data = {}
    ligands = []
    water_count = ion_count = 0

    for chain in model:
        if chain.id not in selected:
            continue
        residues = []
        for res in chain:
            resname = res.get_resname().strip()
            if is_water(res):
                water_count += 1
            elif is_amino_acid(res):
                num = res.get_id()[1]
                residues.append((AA_3TO1[resname], num,
                                 residue_ss(segments, chain.id, num)))
            elif is_ion(res):
                ion_count += 1
            
            # Si el residuo está en la lista de retenidos, se queda en la proteína
            if resname in retained_set:
                pass
            elif is_ligand(res, retained_set):
                ligands.append((resname, res.get_id()[1], chain.id))
        if residues:
            chains_data[chain.id] = residues

    class ProteinSelect(PDB.Select):
        def accept_model(self, m):
            return m.id == model_id

        def accept_chain(self, chain):
            return chain.id in selected

        def accept_residue(self, residue):
            resname = residue.get_resname().strip()
            if is_amino_acid(residue):
                return True
            if resname in retained_set:
                return True  # <-- Conserva cofactores e iones específicos aunque se filtren los demás
            if not remove_water and is_water(residue):
                return True
            if not remove_ions and is_ion(residue):
                return True
            return False

    class LigandSelect(PDB.Select):
        def accept_model(self, m):
            return m.id == model_id

        def accept_chain(self, chain):
            return chain.id in selected

        def accept_residue(self, residue):
            resname = residue.get_resname().strip()
            if resname in retained_set:
                return False  # <-- Evita que los retenidos se extraigan como ligandos móviles
            return is_ligand(residue, retained_set)

    
    writer = PDB.PDBIO()
    writer.set_structure(structure)

    buf = io.StringIO()
    writer.save(buf, ProteinSelect())
    cleaned_pdb_str = ss_header + buf.getvalue()

    buf = io.StringIO()
    writer.save(buf, LigandSelect())
    ligand_pdb_str = buf.getvalue()

    return {
        "cleaned": cleaned_pdb_str,
        "ligand": ligand_pdb_str,
        "chains": chains_data,
        "water": water_count,
        "ions": ion_count,
        "ligands": ligands,
        "ss_source": ss_source,
    }


def calculate_protein_properties(sequence_str):
    if not sequence_str or len(sequence_str) < 3:
        return None
    try:
        clean_seq = re.sub(r'[^ACDEFGHIKLMNPQRSTVWY]', 'A', sequence_str)
        analyser = ProtParam.ProteinAnalysis(clean_seq)
        return {
            "length": len(clean_seq),
            "mw_kDa": round(analyser.molecular_weight() / 1000.0, 2),
            "pi": round(analyser.isoelectric_point(), 2),
            "aromaticity": round(analyser.aromaticity() * 100, 1),
            "instability": round(analyser.instability_index(), 1),
        }
    except Exception:
        return None


def format_chain_block(residues, width=60):
    out = []
    for i in range(0, len(residues), width):
        part = residues[i:i + width]
        seq = "".join(r[0] for r in part)
        ss = "".join({'H': 'H', 'E': 'E'}.get(r[2], '-') for r in part)
        out.append(f"{part[0][1]:>5}  {seq}  {part[-1][1]}")
        out.append(f"       {ss}")
        out.append("")
    return "\n".join(out)


# --- VISOR 3D ---

STYLE_OPTIONS = [
    "Cartoon (flechas)",
    "Cartoon ovalado",
    "Tubo (trace)",
    "Esqueleto (Backbone)",
    "Palos (Sticks)",
    "Bolas y palos",
    "Líneas (Wireframe)",
    "Esferas (van der Waals)",
    "Superficie + Cartoon",
]

COLOR_OPTIONS = [
    "Arcoíris (N→C)", "Por cadena", "Estructura secundaria", "Propiedad del residuo",
    "Factor B", "Cian", "Blanco", "Naranja", "Magenta",
]
SOLID_COLORS = {"Cian": "#19e3c5", "Blanco": "#f2f2f2", "Naranja": "#ff9f43", "Magenta": "#ff4fd8"}

BACKBONE_ATOMS = ['N', 'CA', 'C', 'O']
SS_COLORS = {'coil': '#6b7280', 'h': '#ff4b5c', 's': '#ffd166'}
PROPERTY_GROUPS = [
    (['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO', 'MSE'], '#ff9f43'),  # hidrofóbicos
    (['SER', 'THR', 'ASN', 'GLN', 'CYS', 'TYR', 'GLY'], '#19e3c5'),                # polares
    (['LYS', 'ARG', 'HIS'], '#4d7cff'),                                             # básicos (+)
    (['ASP', 'GLU'], '#ff4b5c'),                                                    # ácidos (−)
]


def style_dict(style_type, c):
    """Devuelve el estilo 3Dmol para un tipo de visualización y una especificación de color c."""
    if style_type == "Cartoon (flechas)":
        return {'cartoon': dict(c, arrows=True, thickness=0.35)}
    if style_type == "Cartoon ovalado":
        return {'cartoon': dict(c, style='oval', arrows=True, thickness=0.4)}
    if style_type == "Tubo (trace)":
        return {'cartoon': dict(c, style='trace', thickness=0.6)}
    if style_type == "Esqueleto (Backbone)":
        return {'stick': dict(c, radius=0.25)}
    if style_type == "Palos (Sticks)":
        return {'stick': dict(c, radius=0.14)}
    if style_type == "Bolas y palos":
        return {'stick': dict(c, radius=0.12), 'sphere': dict(c, scale=0.25)}
    if style_type == "Líneas (Wireframe)":
        return {'line': dict(c, linewidth=1.5)}
    if style_type == "Esferas (van der Waals)":
        return {'sphere': dict(c, scale=1.0)}
    return {'cartoon': dict(c, arrows=True, thickness=0.3)}  # Superficie + Cartoon


def simple_color(mode, rmin, rmax):
    """Especificación de color para los modos que no dependen de selecciones."""
    if mode == "Por cadena":
        return {'colorscheme': 'chain'}
    if mode == "Factor B":
        if st.session_state.get("is_plddt", False):
            # En 3Dmol.js, 'roygb' mapea min -> Azul y max -> Rojo.
            # Para pLDDT (IA): 100 = Azul (alta confianza), 50 = Rojo (baja confianza).
            return {'colorscheme': {'prop': 'b', 'gradient': 'roygb', 'min': 100, 'max': 50}}
        # Para Factor B clásico (experimental): 10 Å² = Azul (rígido), 80 Å² = Rojo (móvil).
        return {'colorscheme': {'prop': 'b', 'gradient': 'roygb', 'min': 10, 'max': 80}}
    if mode in SOLID_COLORS:
        return {'color': SOLID_COLORS[mode]}
    return {'colorscheme': {'prop': 'resi', 'gradient': 'roygb', 'min': rmin, 'max': rmax}}


def apply_plddt_colors(view, base, style_type):
    """Aplica la paleta oficial de AlphaFold/Boltz por rangos de B-factor."""
    bands = [
        ([90, 100], '#0053D6'),  # Muy alta (>90) - Azul oscuro
        ([70, 90],  '#65CBF3'),  # Alta (70-90) - Azul claro / Cian
        ([50, 70],  '#FFDB13'),  # Baja (50-70) - Amarillo
        ([0, 50],   '#FF7D45'),  # Muy baja (<50) - Naranja
    ]
    for b_range, hex_color in bands:
        view.setStyle(dict(base, b=b_range), style_dict(style_type, {'color': hex_color}))


def build_3dmol_view(pdb_str, ligand_str, style_type, color_mode, show_protein, show_ligand,
                     rmin, rmax, surf_opacity, show_pocket, outline, spin, inter=None, cofactors=()):
    view = py3Dmol.view(width=700, height=560)
    view.setBackgroundColor('#000000')
    if outline:
        view.setViewStyle({'style': 'outline', 'color': '#ffffff', 'width': 0.10})   # silueta blanca (el negro no se ve sobre fondo negro)

    model_idx = 0
    prot_idx = None
    lig_idx = None

    if show_protein and pdb_str:
        view.addModel(pdb_str, "pdb")
        prot_idx = model_idx
        model_idx += 1

        base = {'model': prot_idx}
        if style_type == "Esqueleto (Backbone)":
            view.setStyle(base, {})                 # ocultar todo y pintar solo el esqueleto
            base = dict(base, atom=BACKBONE_ATOMS)

        if color_mode == "Estructura secundaria":
            view.setStyle(base, style_dict(style_type, {'color': SS_COLORS['coil']}))
            view.setStyle(dict(base, ss='h'), style_dict(style_type, {'color': SS_COLORS['h']}))
            view.setStyle(dict(base, ss='s'), style_dict(style_type, {'color': SS_COLORS['s']}))
        elif color_mode == "Propiedad del residuo":
            view.setStyle(base, style_dict(style_type, {'color': '#9aa0aa'}))
            for resns, col in PROPERTY_GROUPS:
                view.setStyle(dict(base, resn=resns), style_dict(style_type, {'color': col}))
        elif color_mode == "Factor B" and st.session_state.get("is_plddt", False):
            apply_plddt_colors(view, base, style_type)
        else:
            view.setStyle(base, style_dict(style_type, simple_color(color_mode, rmin, rmax)))
            

        # Aguas e iones conservados -> esferas pequeñas
        view.addStyle({'model': prot_idx, 'resn': sorted(WATER_NAMES)},
                      {'sphere': {'radius': 0.3, 'color': '#ff4b5c'}})
        view.addStyle({'model': prot_idx, 'resn': sorted(COMMON_IONS)},
                      {'sphere': {'radius': 0.6, 'colorscheme': 'Jmol'}})
        
        # ESTILO PARA LOS COFACTORES CONSERVADOS (Sticks) ---
        if cofactors:
            view.addStyle({'model': prot_idx, 'resn': list(cofactors)},
                          {'stick': {'colorscheme': 'yellowCarbon', 'radius': 0.18},
                           'sphere': {'colorscheme': 'yellowCarbon', 'scale': 0.25}})

        if style_type == "Superficie + Cartoon":
            if color_mode == "Por cadena":
                surf = {'colorscheme': 'chain'}
            elif color_mode in SOLID_COLORS:
                surf = {'color': SOLID_COLORS[color_mode]}
            elif color_mode == "Arcoíris (N→C)":
                surf = {'colorscheme': {'prop': 'resi', 'gradient': 'roygb', 'min': rmin, 'max': rmax}}
            elif color_mode == "Factor B":
                surf = simple_color("Factor B", rmin, rmax)
            else:
                surf = {'color': '#b8bcc6'}
            view.addSurface(py3Dmol.SES, dict(surf, opacity=surf_opacity), {'model': prot_idx})

    if show_ligand and ligand_str and ligand_str.strip():
        view.addModel(ligand_str, "pdb")
        lig_idx = model_idx
        view.setStyle({'model': lig_idx},
                      {'stick': {'colorscheme': 'greenCarbon', 'radius': 0.25},
                       'sphere': {'colorscheme': 'greenCarbon', 'scale': 0.25}})

    if show_pocket and prot_idx is not None:   # lista de residuos calculada con pocket_residues()
        by_chain = {}
        for r in show_pocket:
            by_chain.setdefault(r["chain"], []).append(r["resnum"])
        for ch, nums in by_chain.items():
            view.addStyle({'model': prot_idx, 'chain': ch, 'resi': sorted(nums)},
                          {'stick': {'colorscheme': 'cyanCarbon', 'radius': 0.16}})
        if len(show_pocket) <= 40:
            for r in show_pocket:
                x, y, z = r["xyz"]
                view.addLabel(f"{r['resname']}{r['resnum']}",
                              {'position': {'x': x, 'y': y, 'z': z}, 'fontSize': 11, 'fontColor': 'white',
                               'backgroundColor': '#000000', 'backgroundOpacity': 0.5,
                               'borderThickness': 0, 'inFront': True, 'showBackground': True})

    if inter and inter.get("items"):
        draw_interactions(view, prot_idx, inter["items"], inter.get("labels", True))

    if show_pocket and prot_idx is not None:
        sels = [{'model': prot_idx, 'chain': ch, 'resi': sorted(nums)} for ch, nums in by_chain.items()]
        view.zoomTo(sels[0] if len(sels) == 1 else {'or': sels})     # centra la vista en el bolsillo
    else:
        view.zoomTo()
    if spin:
        view.spin(True)
    return view



# --- PREPARACIÓN PARA DOCKING (hidrógenos, cargas, SDF, PDBQT) ---

@st.cache_data(show_spinner=False)
def extract_single_ligand(pdb_text, resname, resnum, chain_id):
    """PDB con un único ligando (residuo concreto)."""
    structure = PDB.PDBParser(QUIET=True).get_structure("l", io.StringIO(pdb_text))
    model = next(iter(structure))

    class Sel(PDB.Select):
        def accept_model(self, m):
            return m.id == model.id

        def accept_chain(self, c):
            return c.id == chain_id

        def accept_residue(self, r):
            return is_ligand(r) and r.get_resname().strip() == resname and r.get_id()[1] == resnum

    buf = io.StringIO()
    w = PDB.PDBIO()
    w.set_structure(structure)
    w.save(buf, Sel())
    return buf.getvalue()


def fetch_ligand_smiles(resname):
    """SMILES de referencia del ligando (Chemical Component Dictionary de RCSB)."""
    url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{resname.strip().upper()}"
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=15) as r:
            data = json.loads(r.read().decode('utf-8'))
    except Exception:
        return ""
    d = data.get("rcsb_chem_comp_descriptor") or {}
    smi = d.get("smiles_stereo") or d.get("smiles")
    if not smi:
        for x in data.get("pdbx_chem_comp_descriptor") or []:
            if "SMILES" in str(x.get("type", "")):
                smi = x.get("descriptor")
                break
    return smi or ""


def pdb_coords(pdb_str):
    """Coordenadas de átomos pesados de un bloque PDB."""
    pts = []
    for l in pdb_str.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            el = (l[76:78].strip() or l[12:16].strip()[:1]).upper()
            if el != "H":
                pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return pts


def _clean_extra_hydrogens_pdb(pdb_text: str) -> str:
    """Elimina H añadidos con choque (<0.90 Å) o sobre carbonos que ya tienen 4 enlaces."""
    atoms = {}       # serial -> dict(line, elem, x, y, z)
    conect = {}      # serial -> list of connected serials (con duplicados = orden de enlace)
    other_lines = []

    for line in pdb_text.splitlines():
        rec = line[:6].strip()
        if rec in ("ATOM", "HETATM") and len(line) >= 54:
            try:
                serial = int(line[6:11])
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                elem = line[76:78].strip().upper() if len(line) >= 78 else line[12:16].strip()[0].upper()
                atoms[serial] = {"line": line, "elem": elem, "x": x, "y": y, "z": z}
            except ValueError:
                other_lines.append(line)
        elif rec == "CONECT":
            parts = line[6:].split()
            if parts:
                try:
                    src = int(parts[0])
                    dsts = [int(p) for p in parts[1:]]
                    conect.setdefault(src, []).extend(dsts)
                except ValueError:
                    other_lines.append(line)
        else:
            if rec not in ("MASTER", "END"):
                other_lines.append(line)

    # Calcular grado/enlaces actuales por átomo desde CONECT
    degree = {s: len(dsts) for s, dsts in conect.items()}

    remove_serials = set()
    for s, info_a in atoms.items():
        if info_a["elem"] != "H":
            continue

        # 1) Comprobar distancia a cualquier átomo pesado
        too_close = False
        for o_s, info_o in atoms.items():
            if o_s == s or info_o["elem"] == "H":
                continue
            dist = math.dist((info_a["x"], info_a["y"], info_a["z"]),
                             (info_o["x"], info_o["y"], info_o["z"]))
            if dist < 0.90:
                too_close = True
                break

        # 2) Comprobar si está conectado a un carbono que ya tiene >= 4 enlaces
        over_bonded_c = False
        for src, dsts in conect.items():
            if s in dsts and src in atoms and atoms[src]["elem"] == "C":
                if degree.get(src, 0) > 4:
                    over_bonded_c = True
                    break

        if too_close or over_bonded_c:
            remove_serials.add(s)
            for src, dsts in conect.items():
                if s in dsts:
                    degree[src] = max(0, degree.get(src, 0) - 1)

    if not remove_serials:
        return pdb_text

    out_lines = list(other_lines)
    for s, info_a in atoms.items():
        if s not in remove_serials:
            out_lines.append(info_a["line"])

    for src in sorted(conect.keys()):
        if src in remove_serials:
            continue
        kept_dsts = [d for d in conect[src] if d not in remove_serials]
        if kept_dsts:
            out_lines.append(f"CONECT{src:5d}" + "".join(f"{d:5d}" for d in kept_dsts))

    out_lines.append("END")
    return "\n".join(out_lines) + "\n"


def _finalize_ligand(obmol, name, ph, info):
    """Cargas Gasteiger (con alerta y respaldo MMFF94 para Se/B/metales) + SDF / PDB / PDBQT."""
    charge_method = "Gasteiger"
    try:
        obmol.calccharges("gasteiger")
        charges = [a.partialcharge for a in obmol.atoms]
        # Open Babel no lanza error con Se (34) o B (5), pero deja su carga parcial en 0.0 o NaN
        unparam_heavy = [
            a.atomicnum for a in obmol.atoms
            if a.atomicnum in (5, 34) and abs(a.partialcharge) < 1e-6
        ]
        if any(c != c for c in charges) or unparam_heavy or (len(charges) > 1 and all(abs(c) < 1e-6 for c in charges)):
            raise ValueError("Gasteiger no parametrizado")
    except Exception:
        try:
            obmol.calccharges("mmff94")
            charge_method = "MMFF94"
            info.append("⚠️ No se pudieron calcular cargas Gasteiger (elemento no soportado como Se/B); se aplicó MMFF94 como alternativa.")
        except Exception:
            charge_method = "neutras (0.0)"
            info.append("⚠️ No se pudieron calcular cargas Gasteiger ni MMFF94; se exporta con cargas neutras (Vina las ignora).")

    obmol.title = name
    net_charge = sum(a.formalcharge for a in obmol.atoms)

    
    sdf = obmol.write("sdf")
    pdb_h = obmol.write("pdb")
    pdb_h = _clean_extra_hydrogens_pdb(pdb_h)

    pdbqt, engine = None, "Open Babel"
    if HAS_MEEKO and HAS_RDKIT:
        try:
            rd = Chem.MolFromMolBlock(sdf, removeHs=False)
            setups = MoleculePreparation().prepare(rd)
            txt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
            if not ok:
                raise RuntimeError(err)
            pdbqt, engine = txt, "Meeko"
        except Exception as e:
            info.append(f"ℹ️ Meeko omitido ({str(e)[:60]}); PDBQT generado con Open Babel.")

    if pdbqt is None:
        pdbqt = obmol.write("pdbqt")
        if re.search(r"\bSe\b", pdbqt):
            pdbqt = re.sub(r"(\s)Se(\s*$)", r"\1S \2", pdbqt, flags=re.MULTILINE)
            info.append("ℹ️ Tipo de átomo 'Se' mapeado a 'S' en el PDBQT para compatibilidad con AutoDock Vina.")

    tors = re.search(r"TORSDOF\s+(\d+)", pdbqt)
    return {
        "name": name, "sdf": sdf, "pdb": pdb_h, "pdbqt": pdbqt, "engine": engine,
        "charge_method": charge_method, "info": info,
        "net_charge": net_charge, "n_atoms": len(obmol.atoms),
        "torsions": int(tors.group(1)) if tors else None,
    }


def prepare_ligand(lig_pdb, smiles, ph, name):
    """Ligando cristalográfico -> órdenes de enlace (plantilla SMILES) -> H a pH -> SDF/PDBQT."""
    info = []
    obmol = None
    clean_smiles = "".join((smiles or "").split())

    if HAS_RDKIT and clean_smiles:
        try:
            raw = Chem.MolFromPDBBlock(lig_pdb, sanitize=False, removeHs=False)
            if raw is None:
                raise ValueError("No se pudo leer el bloque PDB del ligando con RDKit.")
    
            tpl = Chem.MolFromSmiles(clean_smiles)
            if tpl is None:
                raise ValueError("SMILES no compatible con RDKit; se usa Open Babel.")
    
            fixed = AllChem.AssignBondOrdersFromTemplate(tpl, raw)
            Chem.SanitizeMol(fixed)
            obmol = pybel.readstring("mol", Chem.MolToMolBlock(fixed))
            info.append("✅ Órdenes de enlace asignados con la plantilla SMILES.")
        except Exception as e:
            info.append(
                f"ℹ️ Plantilla SMILES no aplicada ({str(e)[:120]}). "
                "Se han inferido enlaces con Open Babel y revisado valencias."
            )

    if obmol is None:
        obmol = pybel.readstring("pdb", lig_pdb)
        info.append(
            "⚠️ Enlaces y órdenes inferidos por geometría: revisa el resultado "
            "(un SMILES correcto da un resultado mucho más fiable)."
        )

    obmol.OBMol.DeleteHydrogens()
    obmol.OBMol.AddHydrogens(False, True, float(ph))  # todos los H, estados de ionización a este pH
    return _finalize_ligand(obmol, name, ph, info)


def safe_name(text, default="lig"):
    t = re.sub(r"[^A-Za-z0-9_.-]", "_", (text or "").strip())[:40].strip("._")
    return t or default


def read_external_ligands(filename, data, limit=500):
    """Lee ligandos de SDF/MOL/MOL2/PDB/SMI con Open Babel. Devuelve [(nombre, molécula pybel)]."""
    ext = filename.rsplit(".", 1)[-1].lower() if "." in filename else "smi"
    fmt = {"sdf": "sdf", "sd": "sdf", "mol": "mol", "mol2": "mol2", "pdb": "pdb", "ent": "pdb",
           "smi": "smi", "smiles": "smi", "txt": "smi"}.get(ext)
    if fmt is None:
        raise ValueError(f"Formato no soportado: .{ext}")
    base = safe_name(filename.rsplit(".", 1)[0], "lig")
    out, used = [], set()
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, f"in.{fmt}")
        with open(path, "wb") as f:
            f.write(data)
        for k, m in enumerate(pybel.readfile(fmt, path)):
            if k >= limit:
                break
            name = safe_name(m.title, f"{base}_{k + 1}")
            if name in used:
                name = f"{name}_{k + 1}"
            used.add(name)
            out.append((name, m))
    return out


def prepare_external_ligand(obmol, name, ph, smiles=None):
    """Ligando externo -> fragmento principal -> 3D (RDKit si hay SMILES) -> H a pH -> SDF/PDBQT."""
    info = []
    built_from_smiles = False

    # 1. Si tenemos el SMILES original, RDKit genera el 3D primero para no perder @ y @@ en Open Babel
    if smiles and HAS_RDKIT:
        try:
            # Conservar el fragmento mayor si es una sal (ej. SMILES con '.')
            main_smi = max(smiles.split("."), key=len)
            rd = Chem.MolFromSmiles(main_smi)
            if rd is not None:
                unassigned = [c for c in Chem.FindMolChiralCenters(rd, includeUnassigned=True) if c[1] == "?"]
                rd = Chem.AddHs(rd)
                params = AllChem.ETKDGv3()
                params.randomSeed = 42
                if AllChem.EmbedMolecule(rd, params) != 0:
                    params.useRandomCoords = True
                    if AllChem.EmbedMolecule(rd, params) != 0:
                        raise RuntimeError("no se pudo generar la conformación")
                try:
                    AllChem.MMFFOptimizeMolecule(rd, maxIters=1000)
                except Exception:
                    AllChem.UFFOptimizeMolecule(rd, maxIters=1000)

                # Pasar la estructura ya en 3D a Open Babel para ajustar protonación a pH
                obmol = pybel.readstring("mol", Chem.MolToMolBlock(rd))
                obmol.OBMol.DeleteHydrogens()
                obmol.OBMol.AddHydrogens(False, True, float(ph))
                built_from_smiles = True
                if unassigned:
                    info.append(f"⚠️ SMILES sin estereoquímica definida en {len(unassigned)} centro(s) quiral(es); ETKDG asignó una configuración al azar.")
                else:
                    info.append("✅ Conformación 3D generada con ETKDG + MMFF respetando la estereoquímica del SMILES.")
        except Exception as e:
            info.append(f"⚠️ RDKit directo desde SMILES falló ({str(e)[:60]}); se usa flujo estándar.")

    # 2. Flujo estándar para archivos subidos (SDF, MOL2, PDB) o respaldo si falló el punto 1
    if not built_from_smiles:
        try:
            obmol.OBMol.StripSalts(0)
        except Exception:
            pass
        dim = obmol.OBMol.GetDimension()
        obmol.OBMol.DeleteHydrogens()
        obmol.OBMol.AddHydrogens(False, True, float(ph))
        if dim == 3:
            info.append("✅ Se conservan las coordenadas 3D de la entrada; H añadidos a pH %s." % ph)
        else:
            built = False
            if HAS_RDKIT:
                try:
                    rd = Chem.MolFromMolBlock(obmol.write("mol"), removeHs=False)
                    unassigned = [c for c in Chem.FindMolChiralCenters(rd, includeUnassigned=True) if c[1] == "?"]
                    params = AllChem.ETKDGv3()
                    params.randomSeed = 42
                    if AllChem.EmbedMolecule(rd, params) != 0:
                        params.useRandomCoords = True
                        if AllChem.EmbedMolecule(rd, params) != 0:
                            raise RuntimeError("no se pudo generar la conformación")
                    try:
                        AllChem.MMFFOptimizeMolecule(rd, maxIters=1000)
                    except Exception:
                        AllChem.UFFOptimizeMolecule(rd, maxIters=1000)
                    obmol = pybel.readstring("mol", Chem.MolToMolBlock(rd))
                    built = True
                    if unassigned:
                        info.append(f"⚠️ Entrada 2D sin estereoquímica definida en {len(unassigned)} centro(s) quiral(es); ETKDG asignó una configuración al azar.")
                    else:
                        info.append("✅ Conformación 3D generada con ETKDG + MMFF respetando la estereoquímica.")
                except Exception as e:
                    info.append(f"⚠️ RDKit no pudo generar el 3D ({str(e)[:80]}); se usa Open Babel.")
            if not built:
                obmol.make3D("mmff94", 500)
                info.append("✅ Conformación 3D generada con Open Babel (MMFF94).")

    return _finalize_ligand(obmol, name, ph, info)


def zip_files(files):
    """{nombre: texto} -> bytes de un ZIP."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for fname, content in files.items():
            z.writestr(fname, content)
    return buf.getvalue()


def _charge_cofactors_to_pdbqt(
    hetatm_pdb_block: str,
    ph: float = 7.4,
    explicit_map: dict[str, str] | None = None,
    reserved_names: set[str] | None = None,
) -> tuple[str, list[str]]:
    """Convierte bloques HETATM de cofactores a líneas PDBQT rígidas sin fallar por cargas Gasteiger."""
    warnings = []
    if not hetatm_pdb_block.strip():
        return "", warnings

    # 1. Recolectar nombres de residuo presentes en el bloque HETATM y normalizar sin colisiones
    raw_resnames = []
    for line in hetatm_pdb_block.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 20:
            raw_resnames.append(line[17:20].strip())

    raw_to_short, _ = normalize_resnames_map(
        raw_resnames,
        reserved_names=reserved_names,
        explicit_map=explicit_map,
    )

    # 2. Aplicar nombres normalizados (<=3 chars) alineados en columnas 18-20
    clean_lines = []
    for line in hetatm_pdb_block.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 20:
            r_up = line[17:20].strip().upper()
            short_res = raw_to_short.get(r_up, r_up[:3] if len(r_up) > 3 else r_up)
            line = line[:17] + f"{short_res:<3}" + line[20:]
        clean_lines.append(line)
    pdb_clean = "\n".join(clean_lines) + "\n"

    obmol = pybel.readstring("pdb", pdb_clean)
    obmol.OBMol.DeleteHydrogens()
    obmol.OBMol.AddHydrogens(False, True, float(ph))

    # Intentar Gasteiger -> respaldo MMFF94 -> respaldo cargas 0.0 (Vina no usa cargas parciales)
    try:
        obmol.calccharges("gasteiger")
        charges = [a.partialcharge for a in obmol.atoms]
        if any(c != c for c in charges) or (len(charges) > 1 and all(abs(c) < 1e-6 for c in charges)):
            raise ValueError("Gasteiger no válido")
    except Exception:
        try:
            obmol.calccharges("mmff94")
            warnings.append("ℹ️ Cofactores parametrizados con cargas MMFF94 (Gasteiger no soportado).")
        except Exception:
            for a in obmol.atoms:
                a.OBAtom.SetPartialCharge(0.0)
            warnings.append("ℹ️ Cofactores exportados con cargas neutras 0.000 (AutoDock Vina no las usa en su scoring).")

    # Exportar como receptor rígido (-xr) para que no añada etiquetas ROOT/BRANCH
    pdbqt_cof = obmol.write("pdbqt", opt={"r": None})

    # Extraer solo líneas ATOM/HETATM válidas
    atom_lines = [l for l in pdbqt_cof.splitlines() if l.startswith(("ATOM  ", "HETATM"))]
    return "\n".join(atom_lines) + ("\n" if atom_lines else ""), warnings


def prepare_receptor(pdb_str, ph, method):
    """Proteína -> H a pH (PDB2PQR+PROPKA u Open Babel) -> cargas Gasteiger -> PDBQT rígido (+ cofactores HETATM)."""
    info = []
    # Sin aguas para docking
    pdb_str = "\n".join(l for l in pdb_str.splitlines()
                        if not (l.startswith("HETATM") and l[17:20].strip() in WATER_NAMES))
    # Solo átomos: HELIX/SHEET y demás cabeceras acaban en el PDBQT y Vina las rechaza
    pdb_str = "\n".join(l for l in pdb_str.splitlines() if l.startswith(("ATOM", "HETATM", "TER", "END")))

    # Separar proteína (ATOM/TER) de cofactores conservados (HETATM)
    protein_pdb = "\n".join(l for l in pdb_str.splitlines() if l.startswith(("ATOM", "TER", "END")))
    cofactors_pdb = "\n".join(l for l in pdb_str.splitlines() if l.startswith("HETATM"))

    add_h = True
    protonated = protein_pdb

    if method.startswith("PDB2PQR"):
        with tempfile.TemporaryDirectory() as td:
            pin, pout, pqr = (os.path.join(td, n) for n in ("in.pdb", "out.pdb", "out.pqr"))
            with open(pin, "w") as f:
                f.write(protein_pdb)
            cmd = [sys.executable, "-m", "pdb2pqr", "--ff", "AMBER", "--with-ph", str(ph),
                   "--titration-state-method", "propka", "--drop-water", "--keep-chain",
                   "--pdb-output", pout, pin, pqr]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
            if proc.returncode != 0 or not os.path.exists(pout):
                raise RuntimeError("PDB2PQR falló:\n" + (proc.stderr or proc.stdout)[-600:])
            with open(pout) as f:
                protonated = f.read()
        add_h = False
        info.append(f"✅ Protonación con PDB2PQR + PROPKA a pH {ph}.")
    else:
        info.append(f"✅ Protonación con Open Babel a pH {ph} (modelo simple de pKa; "
                    "para His, Cys o sitios activos críticos es preferible PDB2PQR+PROPKA).")

    mol = pybel.readstring("pdb", protonated)
    if add_h:
        mol.OBMol.AddHydrogens(False, True, float(ph))
    n_h = sum(1 for a in mol.atoms if a.atomicnum == 1)
    mol.calccharges("gasteiger")
    pdbqt = mol.write("pdbqt", opt={"r": None})   # receptor rígido, sin ROOT/BRANCH
    pdbqt = "\n".join(l for l in pdbqt.splitlines() if l.startswith(("ATOM", "HETATM", "REMARK"))) + "\n"
    pdb_h = mol.write("pdb") if add_h else protonated

    # Procesar cofactores conservados (si los hay) y fusionarlos en el receptor
    if cofactors_pdb.strip():
        cof_pdbqt, cof_warns = _charge_cofactors_to_pdbqt(cofactors_pdb, ph)
        info.extend(cof_warns)
        if cof_pdbqt:
            pdbqt = pdbqt.rstrip("\n") + "\n" + cof_pdbqt
            pdb_h = pdb_h.rstrip("\n") + "\n" + cofactors_pdb + "\n"
            info.append("✅ Cofactores conservados incluidos en el receptor rígido.")

    n_qt = sum(1 for l in pdbqt.splitlines() if l.startswith(("ATOM", "HETATM")))
    return {"pdbqt": pdbqt, "pdb": pdb_h, "n_h": n_h, "n_atoms_pdbqt": n_qt, "info": info}



# --- INTERACCIONES LIGANDO–PROTEÍNA ---

INTER_COLORS = {
    "Puente de hidrógeno": "#4d9bff",
    "Contacto hidrofóbico": "#c8c8c8",
    "Puente salino": "#ffd166",
    "Apilamiento π": "#ff4fd8",
    "Interacción π–catión": "#ff9f43",
    "Enlace de halógeno": "#19e3c5",
    "Puente de agua": "#7fd1ff",
    "Coordinación metálica": "#c084fc",
    "Contacto polar (aprox.)": "#4d9bff",
    "Contacto hidrofóbico (aprox.)": "#c8c8c8",
}
INTER_EMOJI = {
    "Puente de hidrógeno": "🔵", "Contacto hidrofóbico": "⚪", "Puente salino": "🟡",
    "Apilamiento π": "🟣", "Interacción π–catión": "🟠", "Enlace de halógeno": "🟢",
    "Puente de agua": "💧", "Coordinación metálica": "🟪",
    "Contacto polar (aprox.)": "🔵", "Contacto hidrofóbico (aprox.)": "⚪",
}


def _xyz(o):
    """Coordenadas (x, y, z) de un átomo, anillo o grupo cargado de PLIP."""
    for attr in ("coords", "center"):
        v = getattr(o, attr, None)
        if v is not None:
            try:
                return tuple(float(x) for x in v)
            except TypeError:
                pass
    for attr in ("o", "x", "oxy", "m", "atom"):
        sub = getattr(o, attr, None)
        if sub is not None:
            r = _xyz(sub)
            if r:
                return r
    return None


def _dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


@st.cache_data(show_spinner=False)
def build_complex_pdb(raw_pdb, chains, resname, resnum, chain_id):
    """Complejo para el análisis: proteína (cadenas elegidas) + aguas + iones + UN ligando (con CONECT)."""
    selected = set(chains)
    structure = PDB.PDBParser(QUIET=True).get_structure("c", io.StringIO(raw_pdb))
    model = next(iter(structure))

    def is_target(r):
        return (is_ligand(r) and r.get_resname().strip() == resname
                and r.get_id()[1] == resnum and r.get_parent().id == chain_id)

    class Sel(PDB.Select):
        def accept_model(self, m):
            return m.id == model.id

        def accept_chain(self, c):
            return c.id in selected or c.id == chain_id

        def accept_residue(self, r):
            if is_target(r):
                return True
            if r.get_parent().id not in selected:
                return False
            return is_amino_acid(r) or is_water(r) or is_ion(r)

    buf = io.StringIO()
    w = PDB.PDBIO()
    w.set_structure(structure)
    w.save(buf, Sel(), preserve_atom_numbering=True)
    allowed = selected | {chain_id}
    # Los TER originales ocupan un nº de serie: hay que conservarlos para que los CONECT apunten bien
    raw_ter = {int(l[6:11]): l for l in raw_pdb.splitlines()
               if l.startswith("TER") and l[6:11].strip().isdigit() and len(l) > 21 and l[21] in allowed}
    atom_lines, kept = [], set()
    for l in buf.getvalue().splitlines():
        if l.startswith(("ATOM", "HETATM")) and l[6:11].strip().isdigit():
            atom_lines.append(l)
            serial = int(l[6:11])
            kept.add(serial)
            if serial + 1 in raw_ter:
                atom_lines.append(raw_ter[serial + 1])

    # PLIP necesita los registros de conectividad originales (enlaces covalentes ligando–proteína, SS, etc.)
    extra = []
    for l in raw_pdb.splitlines():
        if l.startswith("CONECT"):
            nums = [int(l[i:i + 5]) for i in range(6, min(len(l), 31), 5) if l[i:i + 5].strip().isdigit()]
            if nums and all(n in kept for n in nums):
                extra.append(l)
        elif l.startswith("LINK") and len(l) > 51 and l[21] in allowed and l[51] in allowed:
            extra.append(l)
        elif l.startswith("SSBOND") and len(l) > 29 and l[15] in allowed and l[29] in allowed:
            extra.append(l)
    header = [l for l in raw_pdb.splitlines() if l.startswith("HEADER")][:1]
    order = {"HEADER": 0, "LINK": 1, "SSBOND": 1}
    extra.sort(key=lambda l: order.get(l.split()[0], 2))
    head_ext = [l for l in extra if not l.startswith("CONECT")]
    conect = [l for l in extra if l.startswith("CONECT")]
    return "\n".join(header + head_ext + atom_lines + conect + ["END"]) + "\n"


_PYBEL_PATCHED = False


def _patch_pybel_for_plip():
    """PLIP pide la InChIKey del ligando solo para sus informes. Algunas instalaciones de
    Open Babel no incluyen el formato InChI y PLIP se detiene; aquí ese paso se vuelve opcional."""
    global _PYBEL_PATCHED
    if _PYBEL_PATCHED:
        return
    original_write = pybel.Molecule.write

    def safe_write(self, format="smi", filename=None, overwrite=False, opt=None):
        if format in ("inchikey", "inchi"):
            try:
                return original_write(self, format, filename, overwrite, opt)
            except Exception:
                return ""
        return original_write(self, format, filename, overwrite, opt)

    pybel.Molecule.write = safe_write
    _PYBEL_PATCHED = True


def _plip_interactions(complex_pdb, key):
    _patch_pybel_for_plip()
    from plip.structure.preparation import PDBComplex
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "complex.pdb")
        with open(path, "w") as f:
            f.write(complex_pdb)
        mol = PDBComplex()
        mol.load_pdb(path)
        mol.analyze()
    sets = mol.interaction_sets
    iset = sets.get(key) or (next(iter(sets.values())) if sets else None)
    if iset is None:
        return []

    items = []

    def add(tipo, i, segs, label, dist=None, lig=None):
        segs = [(a, b) for a, b in segs if a and b]
        if not segs:
            return
        d = float(dist) if dist is not None else _dist(*segs[0])
        items.append({"tipo": tipo, "resname": str(i.restype), "resnum": int(i.resnr),
                      "chain": str(i.reschain), "dist": round(d, 2),
                      "segs": segs, "lig": lig or segs[0][1],
                      "label": label or tuple((segs[0][0][k] + segs[0][1][k]) / 2 for k in range(3))})

    for i in iset.hbonds_pdon:       # proteína = dador, ligando = aceptor
        add("Puente de hidrógeno", i, [(_xyz(i.d), _xyz(i.a))], _xyz(i.d),
            getattr(i, "distance_ad", None), _xyz(i.a))
    for i in iset.hbonds_ldon:       # proteína = aceptor, ligando = dador
        add("Puente de hidrógeno", i, [(_xyz(i.d), _xyz(i.a))], _xyz(i.a),
            getattr(i, "distance_ad", None), _xyz(i.d))
    for i in iset.hydrophobic_contacts:
        add("Contacto hidrofóbico", i, [(_xyz(i.bsatom), _xyz(i.ligatom))], _xyz(i.bsatom),
            i.distance, _xyz(i.ligatom))
    for i in list(iset.saltbridge_lneg) + list(iset.saltbridge_pneg):
        pos, neg = _xyz(i.positive), _xyz(i.negative)
        add("Puente salino", i, [(pos, neg)], pos if i.protispos else neg, i.distance,
            neg if i.protispos else pos)
    for i in iset.pistacking:
        add("Apilamiento π", i, [(_xyz(i.proteinring), _xyz(i.ligandring))], _xyz(i.proteinring),
            i.distance, _xyz(i.ligandring))
    for i in list(iset.pication_laro) + list(iset.pication_paro):
        ring, chg = _xyz(i.ring), _xyz(i.charge)
        add("Interacción π–catión", i, [(ring, chg)], chg if i.protcharged else ring, i.distance,
            ring if i.protcharged else chg)
    for i in iset.halogen_bonds:
        add("Enlace de halógeno", i, [(_xyz(i.don), _xyz(i.acc))], _xyz(i.acc), i.distance, _xyz(i.don))
    for i in iset.water_bridges:
        d, a, w = _xyz(i.d), _xyz(i.a), _xyz(i.water)
        add("Puente de agua", i, [(d, w), (w, a)], d if i.protisdon else a,
            getattr(i, "distance_aw", None), a if i.protisdon else d)
    for i in iset.metal_complexes:
        add("Coordinación metálica", i, [(_xyz(i.metal), _xyz(i.target))], None, i.distance, _xyz(i.target))
    return items


def _geometric_interactions(complex_pdb, resname, resnum, chain_id):
    """Respaldo sin PLIP: contactos polares (N/O ≤ 3.5 Å) e hidrofóbicos (C–C ≤ 4.0 Å). Aproximado."""
    structure = PDB.PDBParser(QUIET=True).get_structure("c", io.StringIO(complex_pdb))
    model = next(iter(structure))
    lig_atoms, prot_atoms = [], []
    for ch in model:
        for r in ch:
            if is_ligand(r) and r.get_resname().strip() == resname and r.get_id()[1] == resnum and ch.id == chain_id:
                lig_atoms += [a for a in r if a.element != "H"]
            elif is_amino_acid(r):
                prot_atoms += [(a, r, ch.id) for a in r if a.element != "H"]
    if not lig_atoms or not prot_atoms:
        return []
    ns = PDB.NeighborSearch([a for a, _, _ in prot_atoms])
    info = {id(a): (r, c) for a, r, c in prot_atoms}
    items, seen_hphob = [], set()
    for la in lig_atoms:
        for pa in ns.search(la.coord, 4.0):
            d = float(la - pa)
            r, c = info[id(pa)]
            el_l, el_p = la.element, pa.element
            if el_l in ("N", "O") and el_p in ("N", "O") and d <= 3.5:
                tipo = "Contacto polar (aprox.)"
            elif el_l == "C" and el_p == "C" and d <= 4.0 and id(pa) not in seen_hphob:
                tipo = "Contacto hidrofóbico (aprox.)"
                seen_hphob.add(id(pa))
            else:
                continue
            p1, p2 = tuple(float(x) for x in pa.coord), tuple(float(x) for x in la.coord)
            items.append({"tipo": tipo, "resname": r.get_resname().strip(), "resnum": int(r.get_id()[1]),
                          "chain": c, "dist": round(d, 2), "segs": [(p1, p2)], "label": p1, "lig": p2})
    return items


_ANALYSIS_VERSION = 3   # súbelo si cambias la lógica de análisis: invalida la caché


@st.cache_data(show_spinner=False)
def _plip_cached(raw_pdb, chains, resname, resnum, chain_id, _version=_ANALYSIS_VERSION):
    """Solo se cachean los éxitos: si PLIP lanza una excepción, Streamlit no guarda nada."""
    cpx = build_complex_pdb(raw_pdb, chains, resname, resnum, chain_id)
    return _plip_interactions(cpx, f"{resname}:{chain_id}:{resnum}")


@st.cache_data(show_spinner=False)
def _geometric_cached(raw_pdb, chains, resname, resnum, chain_id, _version=_ANALYSIS_VERSION):
    cpx = build_complex_pdb(raw_pdb, chains, resname, resnum, chain_id)
    return _geometric_interactions(cpx, resname, resnum, chain_id)


def analyze_interactions(raw_pdb, chains, resname, resnum, chain_id):
    """Devuelve (interacciones, método, aviso). Sin caché propia: los errores nunca se memorizan."""
    if HAS_PLIP:
        try:
            return _plip_cached(raw_pdb, chains, resname, resnum, chain_id), "PLIP", ""
        except Exception as e:
            fallback_msg = (f"PLIP falló ({type(e).__name__}: {str(e)[:120]}); "
                            "se usa el análisis geométrico aproximado.")
    else:
        fallback_msg = "PLIP no está instalado (`pip install plip`); se usa el análisis geométrico aproximado."
    try:
        return (_geometric_cached(raw_pdb, chains, resname, resnum, chain_id),
                "Geométrico (aproximado)", fallback_msg)
    except Exception as e:
        return [], "", f"No se pudieron calcular las interacciones: {e}"


def draw_interactions(view, prot_idx, items, labels):
    """Líneas discontinuas por interacción, residuos implicados en sticks y etiquetas."""
    for it in items:
        col = INTER_COLORS.get(it["tipo"], "#ffffff")
        for p1, p2 in it["segs"]:
            view.addCylinder({
                'start': {'x': p1[0], 'y': p1[1], 'z': p1[2]},
                'end': {'x': p2[0], 'y': p2[1], 'z': p2[2]},
                'radius': 0.06, 'color': col, 'dashed': True,
                'dashLength': 0.25, 'gapLength': 0.15, 'fromCap': 1, 'toCap': 1,
            })

    residues = {}
    for it in items:
        residues.setdefault((it["chain"], it["resnum"]), it)
    if prot_idx is not None:
        by_chain = {}
        for (ch, num) in residues:
            by_chain.setdefault(ch, []).append(num)
        for ch, nums in by_chain.items():
            view.addStyle({'model': prot_idx, 'chain': ch, 'resi': sorted(nums)},
                          {'stick': {'colorscheme': 'cyanCarbon', 'radius': 0.18}})
    if labels:
        for (ch, num), it in residues.items():
            x, y, z = it["label"]
            view.addLabel(f"{it['resname']}{num}",
                          {'position': {'x': x, 'y': y, 'z': z}, 'fontSize': 12, 'fontColor': 'white',
                           'backgroundColor': '#000000', 'backgroundOpacity': 0.55,
                           'borderThickness': 0, 'inFront': True, 'showBackground': True})



# --- MAPA 2D DE INTERACCIONES ---

_DASH = {
    "Puente de hidrógeno": "7,4", "Contacto polar (aprox.)": "7,4",
    "Contacto hidrofóbico": "2,4", "Contacto hidrofóbico (aprox.)": "2,4",
    "Puente salino": "9,3", "Apilamiento π": "10,3,2,3", "Interacción π–catión": "10,3,2,3",
    "Enlace de halógeno": "6,3", "Puente de agua": "3,3", "Coordinación metálica": "0",
}


def _res_color(resname):
    for resns, col in PROPERTY_GROUPS:
        if resname in resns:
            return col
    return "#9aa0aa"


def heavy_atoms(mol):
    """Molécula sin H. Con sanitización (recalcula los H implícitos de los aromáticos); si falla, sin ella."""
    try:
        return Chem.RemoveHs(mol)
    except Exception:
        h = Chem.RemoveHs(mol, sanitize=False)
        h.UpdatePropertyCache(strict=False)
        return h


def ligand_mol_for_map(lig_pdb, smiles=""):
    """Molécula RDKit del ligando (con órdenes de enlace si el SMILES encaja) y coordenadas 3D."""
    mol = None
    if smiles and smiles.strip():
        try:
            raw = Chem.MolFromPDBBlock(lig_pdb, sanitize=False, removeHs=True)
            mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smiles.strip()), raw)
        except Exception:
            mol = None
    if mol is None:
        mol = Chem.MolFromPDBBlock(lig_pdb, sanitize=False, removeHs=True)
        if mol is not None:
            try:
                mol.UpdatePropertyCache(strict=False)
                Chem.SanitizeMol(mol, catchErrors=True)
            except Exception:
                pass
    return mol


def interaction_map_svg(mol, items, title="", dark=True, width=900, height=720):
    """Diagrama 2D estilo LigPlot: ligando dibujado con RDKit y residuos en corona con líneas por tipo."""
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    heavy = heavy_atoms(mol)
    if heavy.GetNumConformers() == 0:
        raise ValueError("El ligando no tiene coordenadas 3D.")
    conf = heavy.GetConformer()
    n = heavy.GetNumAtoms()
    pos3d = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z)
             for i in range(n)]

    m2 = Chem.Mol(heavy)
    try:
        m2.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(m2)
    except Exception:
        pass
    rdDepictor.Compute2DCoords(m2)

    d = rdMolDraw2D.MolDraw2DSVG(width, height)
    d.drawOptions().padding = 0.30
    if dark:
        try:
            rdMolDraw2D.SetDarkMode(d)
        except Exception:
            try:
                d.drawOptions().setBackgroundColour((0, 0, 0, 1))
            except Exception:
                pass
    d.DrawMolecule(m2)
    px = []
    for i in range(n):
        pt = d.GetDrawCoords(i)
        px.append((pt.x, pt.y))
    d.FinishDrawing()
    svg = d.GetDrawingText().replace("encoding='iso-8859-1'", "encoding='UTF-8'")

    fg = "#e8eaed" if dark else "#111111"
    bg_text = "#000000" if dark else "#ffffff"
    cx_l = sum(x for x, _ in px) / n
    cy_l = sum(y for _, y in px) / n

    def nearest(pt):
        return min(range(n), key=lambda k: sum((pt[a] - pos3d[k][a]) ** 2 for a in range(3)))

    nodes = {}
    for it in items:
        key = (it["chain"], it["resnum"], it["resname"])
        nodes.setdefault(key, {"edges": []})["edges"].append((it["tipo"], nearest(it["lig"]), it["dist"]))

    for key, nd in nodes.items():
        mx = sum(px[a][0] for _, a, _ in nd["edges"]) / len(nd["edges"])
        my = sum(px[a][1] for _, a, _ in nd["edges"]) / len(nd["edges"])
        nd["ang"] = math.atan2(my - cy_l, mx - cx_l)

    keys = sorted(nodes, key=lambda k: nodes[k]["ang"])
    N = len(keys)
    angs = [nodes[k]["ang"] for k in keys]
    if N > 1:
        gmin = min(0.42, 2 * math.pi / N * 0.9)
        for _ in range(300):
            for i in range(N):
                j = (i + 1) % N
                gap = angs[j] - angs[i] if j != 0 else angs[0] + 2 * math.pi - angs[-1]
                if gap < gmin:
                    delta = (gmin - gap) / 2
                    angs[i] -= delta
                    angs[j] += delta

    W2, H2 = width / 2, height / 2
    rx, ry = width / 2 - 70, height / 2 - 52
    bw, bh = 98, 34
    multi_chain = len({k[0] for k in keys}) > 1
    out = ['<g font-family="Helvetica, Arial, sans-serif">']
    present = []
    labels_svg = []
    nodes_svg = []

    for ang, key in zip(angs, keys):
        ncx, ncy = W2 + rx * math.cos(ang), H2 + ry * math.sin(ang)
        color = _res_color(key[2])
        for e_i, (tipo, a, dist) in enumerate(nodes[key]["edges"]):
            if tipo not in present:
                present.append(tipo)
            ax, ay = px[a]
            vx, vy = ncx - ax, ncy - ay
            sx = (bw / 2) / abs(vx) if abs(vx) > 1e-6 else float("inf")
            sy = (bh / 2) / abs(vy) if abs(vy) > 1e-6 else float("inf")
            sc = min(sx, sy, 1.0)
            ex, ey = ncx - vx * sc, ncy - vy * sc
            lc = INTER_COLORS.get(tipo, "#ffffff")
            dash = _DASH.get(tipo, "6,4")
            out.append(f'<line x1="{ax:.1f}" y1="{ay:.1f}" x2="{ex:.1f}" y2="{ey:.1f}" '
                       f'stroke="{lc}" stroke-width="2.2" stroke-dasharray="{dash}" stroke-linecap="round"/>')
            t = 0.42 + 0.12 * e_i
            lx, ly = ax + (ex - ax) * t, ay + (ey - ay) * t
            labels_svg.append(   # halo (trazo) + texto: se ve igual en navegadores y en visores SVG simples
                f'<text x="{lx:.1f}" y="{ly - 4:.1f}" font-size="11" fill="{bg_text}" stroke="{bg_text}" '
                f'stroke-width="3.5" text-anchor="middle">{dist:.2f}</text>'
                f'<text x="{lx:.1f}" y="{ly - 4:.1f}" font-size="11" fill="{lc}" text-anchor="middle">'
                f'{dist:.2f}</text>')
        label = f"{key[2]}{key[1]}" + (f" ({key[0]})" if multi_chain else "")
        nodes_svg.append(
            f'<rect x="{ncx - bw / 2:.1f}" y="{ncy - bh / 2:.1f}" width="{bw}" height="{bh}" rx="9" '
            f'fill="{color}" fill-opacity="0.22" stroke="{color}" stroke-width="2"/>'
            f'<text x="{ncx:.1f}" y="{ncy + 5:.1f}" font-size="14" font-weight="bold" fill="{fg}" '
            f'text-anchor="middle">{html_lib.escape(label)}</text>')

    out += nodes_svg + labels_svg

    # Título y leyenda
    if title:
        out.append(f'<text x="14" y="24" font-size="16" font-weight="bold" fill="{fg}">'
                   f'{html_lib.escape(title)}</text>')
    y0 = height - 14 - 18 * (len(present) - 1)
    for k, tipo in enumerate(present):
        yy = y0 + 18 * k
        lc = INTER_COLORS.get(tipo, "#ffffff")
        out.append(f'<line x1="14" y1="{yy - 4}" x2="48" y2="{yy - 4}" stroke="{lc}" stroke-width="2.2" '
                   f'stroke-dasharray="{_DASH.get(tipo, "6,4")}"/>'
                   f'<text x="56" y="{yy}" font-size="12" fill="{fg}">{html_lib.escape(tipo)}</text>')
    leg = [("Hidrofóbico", "#ff9f43"), ("Polar", "#19e3c5"), ("Básico (+)", "#4d7cff"), ("Ácido (−)", "#ff4b5c")]
    for k, (txt, col) in enumerate(leg):
        yy = height - 14 - 18 * (len(leg) - 1 - k)
        out.append(f'<rect x="{width - 130}" y="{yy - 11}" width="14" height="14" rx="3" fill="{col}" '
                   f'fill-opacity="0.35" stroke="{col}"/><text x="{width - 110}" y="{yy}" font-size="12" '
                   f'fill="{fg}">{txt}</text>')
    out.append("</g>")
    return svg.replace("</svg>", "".join(out) + "</svg>")


def svg_img_html(svg, max_width="100%"):
    b64 = base64.b64encode(svg.encode("utf-8")).decode()
    return f'<img src="data:image/svg+xml;base64,{b64}" style="width:{max_width};border-radius:12px;border:1px solid #1e2430">'


def ensure_smiles(pdb_name, lig_label, resname):
    """SMILES del ligando cristalográfico (RCSB), guardado en sesión; sin red queda vacío."""
    k = f"smiles_{pdb_name}_{lig_label}"
    if k not in st.session_state or st.session_state[k] is None:
        st.session_state[k] = fetch_ligand_smiles(resname) or ""
    return st.session_state[k]


# --- RESULTADOS DE DOCKING: LECTURA DE POSES Y ANÁLISIS ---

_SCORE_RE = re.compile(r"REMARK VINA RESULT:\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)")
_SCORE_KEYS = ("minimizedAffinity", "minimized_affinity", "vina_score", "Vina_score", "score",
               "Score", "docking_score", "r_i_docking_score", "affinity")


def parse_vina_scores(text):
    parts = re.split(r"^MODEL", text, flags=re.M)
    chunks = parts[1:] if len(parts) > 1 else [text]
    out = []
    for c in chunks:
        m = _SCORE_RE.search(c)
        out.append(tuple(float(x) for x in m.groups()) if m else (None, None, None))
    return out


def _mol_block(m):
    return Chem.MolToMolBlock(m, kekulize=False)


def detect_pose_format(filename, text):
    ext = filename.rsplit(".", 1)[-1].lower() if "." in filename else ""
    if ext in ("pdbqt", "sdf", "pdb"):
        return ext
    if "$$$$" in text or "M  END" in text:
        return "sdf"
    if "ROOT" in text and "ENDROOT" in text:
        return "pdbqt"
    return "pdb"


@st.cache_data(show_spinner=False)
def load_poses(filename, text, smiles=""):
    """Devuelve (poses, método, avisos). Cada pose: dict(molblock, score, rmsd_lb, rmsd_ub)."""
    fmt = detect_pose_format(filename, text)
    warnings, mols, method = [], [], ""
    scores = []

    if fmt == "pdbqt":
        scores = parse_vina_scores(text)
        if HAS_MEEKO_READ and "REMARK SMILES" in text:   # solo los PDBQT preparados con Meeko lo traen
            try:
                pm = PDBQTMolecule(text, is_dlg=False, skip_typing=True)
                base = RDKitMolCreate.from_pdbqt_mol(pm)[0]
                for conf in base.GetConformers():
                    m = Chem.Mol(base)
                    m.RemoveAllConformers()
                    m.AddConformer(Chem.Conformer(conf), assignId=True)
                    mols.append(m)
                method = "Meeko (órdenes de enlace y H tomados del SMILES guardado en el PDBQT)"
            except Exception as e:
                warnings.append(f"Meeko no pudo leer el PDBQT ({str(e)[:90]}); se usa Open Babel.")
                mols = []
    if fmt == "sdf":
        sup = Chem.SDMolSupplier()
        sup.SetData(text, removeHs=False)
        for m in sup:
            if m is None:
                continue
            sc = None
            props = m.GetPropsAsDict()
            for k in _SCORE_KEYS:
                if k in props:
                    try:
                        sc = float(props[k])
                        break
                    except (TypeError, ValueError):
                        pass
            scores.append((sc, None, None))
            mols.append(m)
        method = "SDF"
    if not mols and fmt in ("pdbqt", "pdb"):
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, f"p.{fmt}")
            with open(path, "w") as f:
                f.write(text)
            obs = list(pybel.readfile(fmt, path))
        for m in obs:
            rd = Chem.MolFromMolBlock(m.write("mol"), sanitize=False, removeHs=False)
            if rd is None:
                continue
            if smiles.strip():
                try:
                    heavy = Chem.RemoveHs(rd, sanitize=False)
                    rd = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smiles.strip()), heavy)
                except Exception as e:
                    warnings.append(f"No se pudo aplicar el SMILES de plantilla ({str(e)[:80]}).")
            mols.append(rd)
        method = "Open Babel" + (" + plantilla SMILES" if smiles.strip() else
                                 " (enlaces inferidos; aporta un SMILES para mayor fiabilidad)")
        if fmt == "pdb":
            scores = [(None, None, None)] * len(mols)
        elif not scores:
            scores = [(None, None, None)] * len(mols)

    cl = parse_cluster_remarks(text) if fmt == "pdbqt" else []
    poses = []
    for k, m in enumerate(mols):
        sc = scores[k] if k < len(scores) else (None, None, None)
        cn, rn = cl[k] if k < len(cl) else (None, None)
        poses.append({"molblock": _mol_block(m), "score": sc[0], "rmsd_lb": sc[1], "rmsd_ub": sc[2],
                      "cluster_n": cn, "runs": rn})
    return poses, method, warnings


def pose_mol(molblock):
    m = Chem.MolFromMolBlock(molblock, removeHs=False, sanitize=False)
    m.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(m, catchErrors=True)
    return m


def build_pose_complex(protein_pdb, mol, chain="Z", resname="LIG", resnum=1):
    """Proteína + pose como HETATM con CONECT (numeración sin colisiones). Devuelve (pdb, clave PLIP)."""
    plines = [l for l in protein_pdb.splitlines() if l.startswith(("ATOM", "HETATM", "TER"))]
    sers = [int(l[6:11]) for l in plines if l[6:11].strip().isdigit()]
    last = max(sers) if sers else 0
    ter = f"TER   {last + 1:5d}"
    serial = last + 2

    heavy = heavy_atoms(mol)
    block = Chem.MolToPDBBlock(heavy)
    ser_map, lig_lines = {}, []
    for l in block.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            old = int(l[6:11])
            ser_map[old] = serial
            lig_lines.append("HETATM" + f"{serial:5d}" + l[11:17] + f"{resname:>3s}" + " " + chain
                             + f"{resnum:4d}" + l[26:])
            serial += 1
    for l in block.splitlines():
        if l.startswith("CONECT"):
            nums = [int(l[i:i + 5]) for i in range(6, len(l.rstrip()), 5) if l[i:i + 5].strip().isdigit()]
            if nums and all(x in ser_map for x in nums):
                lig_lines.append("CONECT" + "".join(f"{ser_map[x]:5d}" for x in nums))
    text = "\n".join(plines + [ter] + lig_lines + ["END"]) + "\n"
    return text, f"{resname}:{chain}:{resnum}"


@st.cache_data(show_spinner=False)
def _plip_complex_cached(complex_pdb, key, _version=_ANALYSIS_VERSION):
    return _plip_interactions(complex_pdb, key)


def analyze_complex(complex_pdb, resname, resnum, chain_id):
    """(interacciones, método, aviso) sobre un complejo ya montado. Los errores no se cachean."""
    key = f"{resname}:{chain_id}:{resnum}"
    if HAS_PLIP:
        try:
            return _plip_complex_cached(complex_pdb, key), "PLIP", ""
        except Exception as e:
            msg = (f"PLIP falló ({type(e).__name__}: {str(e)[:120]}); "
                   "se usa el análisis geométrico aproximado.")
    else:
        msg = "PLIP no está instalado (`pip install plip`); se usa el análisis geométrico aproximado."
    try:
        return _geometric_interactions(complex_pdb, resname, resnum, chain_id), "Geométrico (aproximado)", msg
    except Exception as e:
        return [], "", f"No se pudieron calcular las interacciones: {e}"


def build_pose_view(protein_pdb, mol, items, labels=True, ref_ligand_pdb="", cofactors=()):
    view = py3Dmol.view(width=700, height=560)
    view.setBackgroundColor('#000000')
    view.addModel(protein_pdb, "pdb")
    view.setStyle({'model': 0}, {'cartoon': {'color': '#9aa0aa', 'opacity': 0.85}})
    
    # PINTAR COFACTORES EN STICKS EN LA VISTA DE POSES
    if cofactors:
        view.addStyle({'model': 0, 'resn': list(cofactors)},
                      {'stick': {'colorscheme': 'yellowCarbon', 'radius': 0.20}})
        
    heavy = heavy_atoms(mol)
    view.addModel(Chem.MolToMolBlock(heavy, kekulize=False), "sdf")
    view.setStyle({'model': 1}, {'stick': {'colorscheme': 'magentaCarbon', 'radius': 0.25}})
    if ref_ligand_pdb.strip():
        view.addModel(ref_ligand_pdb, "pdb")
        view.setStyle({'model': 2}, {'stick': {'colorscheme': 'greenCarbon', 'radius': 0.12}})
    if items:
        draw_interactions(view, 0, items, labels)
    view.zoomTo({'model': 1})
    return view


TYPE_CODE = {
    "Puente de hidrógeno": "HB", "Contacto hidrofóbico": "HP", "Puente salino": "SB",
    "Apilamiento π": "πS", "Interacción π–catión": "πC", "Enlace de halógeno": "HX",
    "Puente de agua": "WB", "Coordinación metálica": "MC",
    "Contacto polar (aprox.)": "HB~", "Contacto hidrofóbico (aprox.)": "HP~",
}


def Counter_types(items):
    """{código: nº} por tipo de interacción, para la tabla resumen."""
    out = {}
    for it in items:
        c = TYPE_CODE.get(it["tipo"], "?")
        out[c] = out.get(c, 0) + 1
    return out


def interaction_matrix(per_pose):
    """per_pose: [(etiqueta, items)] -> filas residuo × pose con códigos de interacción."""
    rows = {}
    for label, items in per_pose:
        for it in items:
            k = (it["chain"], it["resnum"], it["resname"])
            rows.setdefault(k, {}).setdefault(label, set()).add(TYPE_CODE.get(it["tipo"], "?"))
    table = []
    for (ch, num, rn), d in rows.items():
        row = {"Residuo": f"{rn}{num}", "Cadena": ch, "Nº poses": len(d)}
        for label, _ in per_pose:
            row[label] = ", ".join(sorted(d.get(label, [])))
        table.append((num, row))
    table.sort(key=lambda t: (-t[1]["Nº poses"], t[0]))
    return [r for _, r in table]



def render_ligand_results(results, pdb_name, prefix, kind="ext"):
    """Tabla, métricas y descargas para uno o varios ligandos preparados."""
    ok = [r for r in results if r.get("ok")]
    bad = [r for r in results if not r.get("ok")]
    r = ok[0] if ok else None

    if len(results) > 1:
        st.dataframe([
            {
                "Ligando": x["name"],
                "Átomos": x.get("n_atoms"),
                "Carga neta": x.get("net_charge"),
                "Torsiones": x.get("torsions"),
                "Cargas": x.get("charge_method", "Gasteiger"),
                "Estado": (" | ".join(x.get("info", []))) if (x.get("ok") and x.get("info")) else (
                    "✅ OK" if x.get("ok") else "❌ " + x.get("error", "")
                ),
            }
            for x in results
        ], hide_index=True, width='stretch')

        if ok:
            st.download_button(
                "📦 Todos los PDBQT (.zip)",
                zip_files({f"{x['name']}.pdbqt": x["pdbqt"] for x in ok}),
                file_name=f"{pdb_name}_ligandos_pdbqt.zip", mime="application/zip",
                type="primary", width='stretch', key=f"{prefix}_zip_qt"
            )
            st.download_button(
                "📦 Todos los SDF (.zip)",
                zip_files({f"{x['name']}.sdf": x["sdf"] for x in ok}),
                file_name=f"{pdb_name}_ligandos_sdf.zip", mime="application/zip",
                width='stretch', key=f"{prefix}_zip_sdf"
            )
            chosen = st.selectbox("Ver / descargar uno:", [x["name"] for x in ok], key=f"{prefix}_sel")
            r = next(x for x in ok if x["name"] == chosen)
    elif bad:
        st.error(f"No se pudo preparar «{bad[0]['name']}»: {bad[0].get('error', '')}")

    if r:
        st.session_state["last_prepared"] = {"name": r["name"], "sdf": r["sdf"], "kind": kind}
        for msg in r.get("info", []):
            if msg.startswith("⚠️"):
                st.warning(msg)
            else:
                st.info(msg)
        a, b, c = st.columns(3)
        a.metric("Átomos (con H)", r["n_atoms"])
        b.metric("Carga neta", f"{r['net_charge']:+d}")
        c.metric("Torsiones", r["torsions"] if r["torsions"] is not None else "—")
        st.caption(f"PDBQT generado con {r['engine']} · cargas {r.get('charge_method', 'Gasteiger')}")
        st.download_button(
            "📥 Ligando (.sdf, con H a pH)", r["sdf"].encode(), file_name=f"{r['name']}.sdf",
            type="primary" if len(results) == 1 else "secondary", width='stretch',
            key=f"{prefix}_sdf"
        )
        st.download_button(
            "📥 Ligando (.pdbqt)", r["pdbqt"].encode(), file_name=f"{r['name']}.pdbqt",
            width='stretch', key=f"{prefix}_qt"
        )
        st.download_button(
            "📥 Ligando (.pdb con H)", r["pdb"].encode(), file_name=f"{r['name']}_H.pdb",
            width='stretch', key=f"{prefix}_pdb"
        )


# --- CRIBADO VIRTUAL MASIVO (BATCH VINA / SLURM JOB ARRAY) ---

_SUMMARIZE_VINA_PY = r'''#!/usr/bin/env python3
"""
Extrae las mejores afinidades de los archivos *_out.pdbqt generados en el cribado virtual
y crea ranking_vina.csv ordenado de mayor a menor afinidad (ΔG más negativo).
Uso: python3 summarize_vina.py
"""
import csv
import glob
import math
import os
import re

R_KCAL = 0.0019872041  # kcal/(mol·K)
TEMP_K = 298.15
SCORE_RE = re.compile(r"REMARK VINA RESULT:\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)")


def format_ki(dg):
    ki = math.exp(dg / (R_KCAL * TEMP_K))
    if ki >= 1.0:
        return "> 1 M"
    for unit, factor in (("mM", 1e-3), ("uM", 1e-6), ("nM", 1e-9)):
        if ki >= factor:
            return f"{ki / factor:.3g} {unit}"
    return f"{ki / 1e-12:.3g} pM"


def main():
    files = sorted(glob.glob(os.path.join("results", "*_out.pdbqt")))
    if not files:
        print("No se encontraron archivos results/*_out.pdbqt")
        return

    ranking = []
    for path in files:
        lig_name = os.path.basename(path).replace("_out.pdbqt", "")
        with open(path, "r", encoding="utf-8", errors="ignore") as fh:
            txt = fh.read()
        scores = [float(m.group(1)) for m in SCORE_RE.finditer(txt)]
        if scores:
            best_dg = scores[0]
            ranking.append({
                "Rank": 0,
                "Ligando": lig_name,
                "Mejor_Afinidad_kcal_mol": round(best_dg, 3),
                "Ki_estimada_298K": format_ki(best_dg),
                "Num_Poses": len(scores),
                "Archivo_Salida": os.path.basename(path),
            })

    ranking.sort(key=lambda r: r["Mejor_Afinidad_kcal_mol"])
    for idx, row in enumerate(ranking, start=1):
        row["Rank"] = idx

    out_csv = "ranking_vina.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["Rank", "Ligando", "Mejor_Afinidad_kcal_mol", "Ki_estimada_298K", "Num_Poses", "Archivo_Salida"],
        )
        writer.writeheader()
        writer.writerows(ranking)

    print(f"Ranking guardado en {out_csv} ({len(ranking)} ligandos evaluados).")
    for row in ranking[:10]:
        print(f"  #{row['Rank']:>3d}  {row['Ligando']:<25s}  {row['Mejor_Afinidad_kcal_mol']:>7.2f} kcal/mol  (Ki ~ {row['Ki_estimada_298K']})")


if __name__ == "__main__":
    main()
'''

def build_vina_colab_notebook(
    pdb_name,
    dock_name,
    cfg_file,
    out_file,
    log_file,
    mode="full",  # "full" | "local"
):
    """Genera un cuaderno .ipynb listo para ejecutar AutoDock Vina en Google Colab."""
    title_mode = (
        "Re-puntuación Local y Minimización con AutoDock Vina"
        if mode == "local"
        else "Docking Molecular con AutoDock Vina"
    )

    intro_md = (
        f"# 🧪 {title_mode} — BioDock Studio\n"
        f"**Sistema:** `{pdb_name}` · **Ligando:** `{dock_name}`\n\n"
        f"### Instrucciones en Google Colab:\n"
        f"1. Sube el archivo `.zip` descargado desde la Pestaña 3 de **BioDock Studio** al panel de archivos de Colab (icono de carpeta a la izquierda).\n"
        f"2. Pulsa **Entorno de ejecución → Ejecutar todas** (`Ctrl+F9`).\n"
        f"3. Al finalizar, se descargará automáticamente `{out_file}` para analizarlo en la **Pestaña 4 (Resultados de Docking)** de BioDock Studio."
    )

    cell_1 = (
        "# Celda 1: Instalar AutoDock Vina y descomprimir paquete\n"
        "!apt-get -qq update && apt-get -qq install -y autodock-vina\n"
        "!unzip -oq *.zip -d docking_run\n"
        "%cd docking_run\n"
        "!ls -la"
    )

    if mode == "local":
        cell_2 = (
            f"# Celda 2: Ejecutar AutoDock Vina (--score_only y --local_only) guardando salida en {log_file}\n"
            f"!echo '=== 1. Evaluación estática (--score_only) ===' > {log_file}\n"
            f"!vina --config {cfg_file} --score_only >> {log_file} 2>&1\n"
            f"!echo '\\n=== 2. Minimización local (--local_only) ===' >> {log_file}\n"
            f"!vina --config {cfg_file} --local_only --out {out_file} >> {log_file} 2>&1\n"
            f"!cat {log_file}"
        )
    else:
        cell_2 = (
            f"# Celda 2: Ejecutar AutoDock Vina v1.2.5 redirigiendo la salida estándar a {log_file}\n"
            f"!vina --config {cfg_file} --out {out_file} > {log_file} 2>&1\n"
            f"!cat {log_file}"
        )

    cell_3 = (
        f"# Celda 3: Descargar el archivo de poses resultante\n"
        f"from google.colab import files\n"
        f"files.download(\"{out_file}\")"
    )

    return make_colab_notebook([
        ("markdown", intro_md),
        ("code", cell_1),
        ("code", cell_2),
        ("code", cell_3),
    ])


def build_batch_vina_colab_notebook(
    pdb_name,
    n_ligands,
    cfg_file="vina_config.txt",
):
    """Genera un cuaderno .ipynb para cribado virtual multiligando con AutoDock Vina en Google Colab."""
    intro_md = (
        f"# 🧪 Cribado Virtual Masivo ({n_ligands} ligandos) con AutoDock Vina — BioDock Studio\n"
        f"**Receptor:** `{pdb_name}` · **Total de ligandos:** `{n_ligands}`\n\n"
        f"### Instrucciones en Google Colab:\n"
        f"1. Sube el archivo `.zip` de cribado descargado desde la Pestaña 3 de **BioDock Studio** al panel de archivos de Colab (icono de carpeta a la izquierda).\n"
        f"2. Pulsa **Entorno de ejecución → Ejecutar todas** (`Ctrl+F9`).\n"
        f"3. Al finalizar, se descargará `{pdb_name}_screening_results.zip` con `ranking_vina.csv` y todos los archivos `<ligando>_out.pdbqt` para inspeccionarlos en la **Pestaña 4** de BioDock Studio."
    )

    cell_1 = (
        "# Celda 1: Instalar AutoDock Vina y descomprimir paquete de cribado\n"
        "!apt-get -qq update && apt-get -qq install -y autodock-vina\n"
        "!unzip -oq *.zip -d screening_run\n"
        "%cd screening_run\n"
        "!ls -la"
    )

    cell_2 = (
        "# Celda 2: Ejecutar cribado completo y generar ranking_vina.csv\n"
        "!python3 run_vina.py --cpu $(nproc)\n"
        "import pandas as pd\n"
        "from pathlib import Path\n"
        "if Path('ranking_vina.csv').exists():\n"
        "    display(pd.read_csv('ranking_vina.csv').head(20))"
    )

    cell_3 = (
        f"# Celda 3: Empaquetar resultados y ranking y descargar ZIP\n"
        f"import shutil\n"
        f"from pathlib import Path\n"
        f"from google.colab import files\n\n"
        f"out_pkg = Path('{pdb_name}_screening_results')\n"
        f"out_pkg.mkdir(exist_ok=True)\n"
        f"if Path('ranking_vina.csv').exists():\n"
        f"    shutil.copy('ranking_vina.csv', out_pkg / 'ranking_vina.csv')\n"
        f"if Path('results').exists():\n"
        f"    shutil.copytree('results', out_pkg / 'results', dirs_exist_ok=True)\n\n"
        f"zip_path = shutil.make_archive(str(out_pkg), 'zip', root_dir='.', base_dir=out_pkg.name)\n"
        f"files.download(zip_path)"
    )

    return make_colab_notebook([
        ("markdown", intro_md),
        ("code", cell_1),
        ("code", cell_2),
        ("code", cell_3),
    ])


def build_single_vina_package(
    pdb_name,
    dock_name,
    box_center,
    box_size,
    mode="full",  # "full" | "local"
    receptor_pdbqt=None,
    ligand_pdbqt=None,
    partition="",
    exhaustiveness=8,
    num_modes=9,
):
    """Genera un paquete ZIP completo para 1 ligando (Docking global o Local-only rescoring/minimización)."""
    cx, cy, cz = box_center
    sx, sy, sz = box_size
    rec_file = f"{pdb_name}_receptor.pdbqt"
    lig_file = f"{dock_name}.pdbqt"
    cfg_file = f"{pdb_name}_{dock_name}_vina_config.txt"
    ipynb_file = f"{pdb_name}_{dock_name}_Vina_Colab.ipynb"
    part_line = f"#SBATCH --partition={partition}\n" if partition else ""

    if mode == "local":
        out_file = f"{dock_name}_minimized.pdbqt"
        log_file = f"{dock_name}_rescore.log"
        sh_file = f"run_rescore_{pdb_name}_{dock_name}.sh"

        cfg_txt = (
            f"receptor = {rec_file}\n"
            f"ligand = {lig_file}\n"
            f"out = {out_file}\n\n"
            f"center_x = {cx:.3f}\n"
            f"center_y = {cy:.3f}\n"
            f"center_z = {cz:.3f}\n\n"
            f"size_x = {sx:.1f}\n"
            f"size_y = {sy:.1f}\n"
            f"size_z = {sz:.1f}\n"
        )

        run_py = f'''#!/usr/bin/env python3
"""Re-puntuación estática (--score_only) y minimización local (--local_only) en PC local."""
import re, shutil, subprocess, sys
from pathlib import Path

vina_exe = shutil.which("vina")
if not vina_exe:
    local_exes = sorted(Path(".").glob("vina*.exe"), reverse=True)
    vina_exe = str(local_exes[0].resolve()) if local_exes else None
if not vina_exe:
    sys.exit("Error: No se encontró 'vina' en el PATH ni vina*.exe en esta carpeta.")

def run_mode(flag, extra=()):
    cmd = [vina_exe, "--config", "{cfg_file}", flag, *extra]
    p = subprocess.run(cmd, capture_output=True, text=True)
    txt = p.stdout + "\\n" + p.stderr
    m = re.search(r"Estimated Free Energy of Binding\\s*:\\s*(-?\\d+\\.\\d+)", txt)
    if not m:
        m = re.search(r"Affinity:\\s*(-?\\d+\\.\\d+)", txt)
    return (float(m.group(1)) if m else None), txt

dg_static, log_static = run_mode("--score_only")
dg_local, log_local = run_mode("--local_only", ["--out", "{out_file}"])

Path("{log_file}").write_text(
    "=== 1. SCORE_ONLY (Pose cruda sin mover) ===\\n" + log_static +
    "\\n=== 2. LOCAL_ONLY (Pose minimizada localmente) ===\\n" + log_local,
    encoding="utf-8"
)
print(f"Energía pose cruda (--score_only):     {{dg_static}} kcal/mol")
print(f"Energía tras minimizar (--local_only): {{dg_local}} kcal/mol")
print(f"Pose relajada guardada en:             {out_file}")
'''

        slurm_sh = f"""#!/usr/bin/env bash
{part_line}#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=rescore_{pdb_name}_{dock_name}
#SBATCH --output=rescore_{pdb_name}_{dock_name}_%j.out
#SBATCH --error=rescore_{pdb_name}_{dock_name}_%j.err

set -euo pipefail
ulimit -s 8192

module purge
module load AutoDock-Vina/1.2.5 2>/dev/null || \\
module load AutoDock-Vina/1.2.3 2>/dev/null || \\
module load AutoDock-Vina/1.1.2-linux_x86 2>/dev/null || \\
module load autodock-vina

receptor="{rec_file}"
ligand="{lig_file}"
config_file="{cfg_file}"
output="{out_file}"
log_file="{log_file}"

export SCRATCH_DIR="/scratch/${{USER}}/${{SLURM_JOB_ID}}"
mkdir -p "${{SCRATCH_DIR}}"
trap 'rm -rf "${{SCRATCH_DIR}}"' EXIT

cp "${{SLURM_SUBMIT_DIR}}/${{receptor}}" "${{SCRATCH_DIR}}/"
cp "${{SLURM_SUBMIT_DIR}}/${{ligand}}" "${{SCRATCH_DIR}}/"
cp "${{SLURM_SUBMIT_DIR}}/${{config_file}}" "${{SCRATCH_DIR}}/"

cd "${{SCRATCH_DIR}}"
echo "=== 1. Evaluación estática (--score_only) ===" | tee "${{log_file}}"
vina --config "${{config_file}}" --score_only | tee -a "${{log_file}}"

echo -e "\\n=== 2. Minimización local (--local_only) ===" | tee -a "${{log_file}}"
vina --config "${{config_file}}" --local_only --out "${{output}}" | tee -a "${{log_file}}"

cp "${{output}}" "${{log_file}}" "${{SLURM_SUBMIT_DIR}}/"
echo "¡Re-puntuación y minimización local finalizadas!"
"""

        readme_txt = (
            f"# Re-puntuación Local y Minimización con AutoDock Vina — BioDock Studio\n\n"
            f"Este paquete evalúa la energía física (ΔG en kcal/mol) de la pose inicial (`{lig_file}`) "
            f"sin realizar búsqueda conformacional global:\n"
            f"1. **`--score_only`**: puntúa las coordenadas exactas de entrada sin mover ningún átomo.\n"
            f"2. **`--local_only`**: relaja localmente torsiones y choques estéricos cercanos y guarda `{out_file}`.\n\n"
            f"## Contenido del paquete\n"
            f"- `{rec_file}`: Receptor preparado en formato PDBQT rígido.\n"
            f"- `{lig_file}`: Ligando protonado en formato PDBQT.\n"
            f"- `{cfg_file}`: Coordenadas de la caja y parámetros de Vina.\n"
            f"- `{ipynb_file}`: Cuaderno listo para ejecutar en **Google Colab** sin instalar nada en tu PC.\n"
            f"- `run_vina.py`: Script de ejecución automática en **PC local**.\n"
            f"- `{sh_file}`: Script de envío a cola **SLURM** en clúster HPC.\n\n"
            f"---\n\n"
            f"## Opción A: Ejecución en Google Colab (sin instalación local)\n"
            f"1. Abre [Google Colab](https://colab.research.google.com/) y sube el cuaderno **`{ipynb_file}`**.\n"
            f"2. Sube también este archivo **`.zip` completo** al panel de archivos de Colab (icono de carpeta a la izquierda).\n"
            f"3. Pulsa **Entorno de ejecución → Ejecutar todas** (`Ctrl+F9`).\n"
            f"4. Al finalizar se descargará **`{out_file}`**, que podrás inspeccionar en la Pestaña 4 de BioDock Studio.\n\n"
            f"## Opción B: Ejecución en PC local (Windows / Linux / macOS)\n"
            f"```bash\n"
            f"python run_vina.py\n"
            f"```\n\n"
            f"## Opción C: Ejecución en clúster HPC (SLURM)\n"
            f"```bash\n"
            f"sbatch {sh_file}\n"
            f"```\n"
        )

    else:
        out_file = f"{dock_name}_out.pdbqt"
        log_file = f"{dock_name}_vina.log"
        sh_file = f"run_vina_{pdb_name}_{dock_name}.sh"

        cfg_txt = (
            f"receptor = {rec_file}\n"
            f"ligand = {lig_file}\n"
            f"out = {out_file}\n\n"
            f"center_x = {cx:.3f}\n"
            f"center_y = {cy:.3f}\n"
            f"center_z = {cz:.3f}\n\n"
            f"size_x = {sx:.1f}\n"
            f"size_y = {sy:.1f}\n"
            f"size_z = {sz:.1f}\n\n"
            f"exhaustiveness = {int(exhaustiveness)}\n"
            f"num_modes = {int(num_modes)}\n"
        )

        run_py = f'''#!/usr/bin/env python3
"""Ejecución de AutoDock Vina (docking completo) en PC local."""
import os, shutil, subprocess, sys
from pathlib import Path

cpus = max(1, (os.cpu_count() or 2) - 1)
vina_exe = shutil.which("vina")
if not vina_exe:
    local_exes = sorted(Path(".").glob("vina*.exe"), reverse=True)
    vina_exe = str(local_exes[0].resolve()) if local_exes else None
if not vina_exe:
    sys.exit("Error: No se encontró 'vina' en el PATH ni vina*.exe en esta carpeta.")

cmd = [vina_exe, "--config", "{cfg_file}", "--cpu", str(cpus)]
print(f"Ejecutando Vina con {{cpus}} CPUs...")
res = subprocess.run(cmd, capture_output=True, text=True)
Path("{log_file}").write_text(res.stdout + "\\n" + res.stderr, encoding="utf-8")
print(res.stdout)
if res.returncode != 0:
    sys.exit(res.stderr)
'''

        slurm_sh = f"""#!/usr/bin/env bash
{part_line}#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --job-name=vina_{pdb_name}_{dock_name}
#SBATCH --output=vina_{pdb_name}_{dock_name}_%j.out
#SBATCH --error=vina_{pdb_name}_{dock_name}_%j.err

set -euo pipefail
ulimit -s 8192

module purge
module load AutoDock-Vina/1.2.5 2>/dev/null || \\
module load AutoDock-Vina/1.2.3 2>/dev/null || \\
module load AutoDock-Vina/1.1.2-linux_x86 2>/dev/null || \\
module load autodock-vina

receptor="{rec_file}"
ligand="{lig_file}"
config_file="{cfg_file}"
output="{out_file}"
log_file="{log_file}"

export SCRATCH_DIR="/scratch/${{USER}}/${{SLURM_JOB_ID}}"
mkdir -p "${{SCRATCH_DIR}}"
trap 'rm -rf "${{SCRATCH_DIR}}"' EXIT

cp "${{SLURM_SUBMIT_DIR}}/${{receptor}}" "${{SCRATCH_DIR}}/"
cp "${{SLURM_SUBMIT_DIR}}/${{ligand}}" "${{SCRATCH_DIR}}/"
cp "${{SLURM_SUBMIT_DIR}}/${{config_file}}" "${{SCRATCH_DIR}}/"

cd "${{SCRATCH_DIR}}"
time vina --config "${{config_file}}" --cpu "${{SLURM_CPUS_PER_TASK:-4}}" | tee "${{log_file}}"

cp "${{output}}" "${{log_file}}" "${{SLURM_SUBMIT_DIR}}/"
echo "¡Trabajo finalizado con éxito!"
"""

        readme_txt = (
            f"# Docking Molecular con AutoDock Vina — BioDock Studio\n\n"
            f"## Contenido del paquete\n"
            f"- `{rec_file}`: Receptor preparado en formato PDBQT rígido.\n"
            f"- `{lig_file}`: Ligando protonado y listo para docking en formato PDBQT.\n"
            f"- `{cfg_file}`: Coordenadas de la caja y parámetros de búsqueda de Vina.\n"
            f"- `{ipynb_file}`: Cuaderno Jupyter listo para ejecutar AutoDock Vina en **Google Colab**.\n"
            f"- `run_vina.py`: Script de ejecución automática en **PC local**.\n"
            f"- `{sh_file}`: Script de envío a cola **SLURM** en clúster HPC.\n\n"
            f"---\n\n"
            f"## Opción A: Ejecución en Google Colab (sin instalación local)\n"
            f"1. Abre [Google Colab](https://colab.research.google.com/) y sube el cuaderno **`{ipynb_file}`** (extraído de este ZIP).\n"
            f"2. Sube también este archivo **`.zip` completo** al panel de archivos de Colab (icono de carpeta a la izquierda).\n"
            f"3. Ejecuta todas las celdas (**Entorno de ejecución → Ejecutar todas** o `Ctrl+F9`).\n"
            f"4. Al finalizar, se descargará **`{out_file}`** con las poses obtenidas para analizarlas en la Pestaña 4 de BioDock Studio.\n\n"
            f"## Opción B: Ejecución en PC local (Windows / Linux / macOS)\n"
            f"```bash\n"
            f"python run_vina.py\n"
            f"```\n\n"
            f"## Opción C: Ejecución en clúster HPC (SLURM)\n"
            f"```bash\n"
            f"sbatch {sh_file}\n"
            f"```\n"
        )

    colab_ipynb = build_vina_colab_notebook(
        pdb_name=pdb_name,
        dock_name=dock_name,
        cfg_file=cfg_file,
        out_file=out_file,
        log_file=log_file,
        mode=mode,
    )

    files = {
        cfg_file: cfg_txt,
        sh_file: slurm_sh,
        "run_vina.py": run_py,
        ipynb_file: colab_ipynb,
        "README.md": readme_txt,
    }
    if receptor_pdbqt:
        files[rec_file] = receptor_pdbqt
    if ligand_pdbqt:
        files[lig_file] = ligand_pdbqt

    return files, cfg_txt, sh_file


def build_batch_vina_package(
    pdb_name,
    ok_ligands,
    receptor_pdbqt,
    box_center,
    box_size,
    partition="",
    exhaustiveness=16,
    num_modes=9,
    max_concurrent=10,
):
    """Genera un paquete ZIP portátil para cribado virtual con AutoDock Vina (Local y SLURM)."""
    cx, cy, cz = box_center
    sx, sy, sz = box_size
    n_ligs = len(ok_ligands)
    rec_file = f"{pdb_name}_receptor.pdbqt"

    # 1. Archivo de configuración maestro (única fuente de verdad para local y HPC)
    vina_config_txt = (
        f"receptor = {rec_file}\n\n"
        f"center_x = {cx:.3f}\n"
        f"center_y = {cy:.3f}\n"
        f"center_z = {cz:.3f}\n\n"
        f"size_x = {sx:.1f}\n"
        f"size_y = {sy:.1f}\n"
        f"size_z = {sz:.1f}\n\n"
        f"exhaustiveness = {int(exhaustiveness)}\n"
        f"num_modes = {int(num_modes)}\n"
    )

    # 2. Ligandos y lista ordenada
    lig_names = []
    files = {"vina_config.txt": vina_config_txt}
    if receptor_pdbqt:
        files[rec_file] = receptor_pdbqt

    used_names = set()
    for idx, lig in enumerate(ok_ligands, 1):
        base = safe_name(lig.get("name") or f"lig_{idx}")
        if base in used_names:
            base = f"{base}_{idx}"
        used_names.add(base)
        lig_names.append(base)
        files[f"ligands/{base}.pdbqt"] = lig["pdbqt"]

    files["ligands_list.txt"] = "\n".join(lig_names) + "\n"

    # 3. Script unificado en Python: ejecuta en PC local y resume resultados (Local y HPC)
    run_vina_py = f'''#!/usr/bin/env python3
"""
Orquestador multiplataforma para AutoDock Vina — Generado por BioDock Studio
Uso:
  python run_vina.py              # Ejecuta el cribado completo en PC local y genera ranking_vina.csv
  python run_vina.py --cpu 4      # Limita el número de hilos de CPU en local
  python run_vina.py --summarize  # Solo recopila resultados existentes (usado también por SLURM)
"""
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


def parse_best_affinity(pdbqt_path: Path):
    """Extrae la mejor afinidad (kcal/mol) de la línea REMARK VINA RESULT."""
    if not pdbqt_path.exists():
        return None
    with pdbqt_path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("REMARK VINA RESULT:"):
                parts = line.split()
                if len(parts) >= 4:
                    try:
                        return float(parts[3])
                    except ValueError:
                        return None
    return None


def summarize_results(lig_names, results_dir: Path, out_csv: Path):
    rows = []
    for name in lig_names:
        out_file = results_dir / f"{{name}}_out.pdbqt"
        aff = parse_best_affinity(out_file)
        rows.append((name, aff, out_file.name if out_file.exists() else "MISSING"))

    rows.sort(key=lambda r: (r[1] is None, r[1] if r[1] is not None else 0.0))

    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["Rank", "Ligand", "Affinity_kcal_mol", "Output_File"])
        for rank, (name, aff, fname) in enumerate(rows, 1):
            aff_str = f"{{aff:.3f}}" if aff is not None else "N/A"
            writer.writerow([rank, name, aff_str, fname])

    ok_count = sum(1 for r in rows if r[1] is not None)
    print(f"\\n[OK] Resumen guardado en {{out_csv}} ({{ok_count}}/{{len(lig_names)}} ligandos completados).")


def main():
    parser = argparse.ArgumentParser(description="Cribado virtual con AutoDock Vina")
    parser.add_argument("--cpu", type=int, default=max(1, (os.cpu_count() or 2) - 1),
                        help="Núcleos de CPU por ligando en local (por defecto: todos menos 1)")
    parser.add_argument("--vina-bin", default="vina", help="Ruta o comando del ejecutable vina")
    parser.add_argument("--summarize", action="store_true",
                        help="Solo genera ranking_vina.csv a partir de results/")
    args = parser.parse_args()

    list_file = Path("ligands_list.txt")
    if not list_file.exists():
        sys.exit("Error: No se encuentra ligands_list.txt en el directorio actual.")

    lig_names = [line.strip() for line in list_file.read_text(encoding="utf-8").splitlines() if line.strip()]
    results_dir = Path("results")
    results_dir.mkdir(exist_ok=True)

    if args.summarize:
        summarize_results(lig_names, results_dir, Path("ranking_vina.csv"))
        return

    vina_exe = shutil.which(args.vina_bin) or args.vina_bin
    if not shutil.which(vina_exe) and not Path(vina_exe).exists():
        # Buscar vina.exe o vina_1.2.*_win.exe en la carpeta actual y rutas estándar de Windows
        local_exes = sorted(Path(".").glob("vina*.exe"), reverse=True)
        std_paths = [
            Path("C:/Program Files (x86)/The Scripps Research Institute/Vina/vina.exe"),
            Path("C:/Program Files/The Scripps Research Institute/Vina/vina.exe"),
        ]
        candidates = local_exes + std_paths
        found = next((c for c in candidates if c.exists()), None)
        if found:
            vina_exe = str(found.resolve())
            print(f"[INFO] Usando ejecutable detectado: {{vina_exe}}")
        else:
            sys.exit(
                f"Error: No se encontró '{{args.vina_bin}}' en el PATH ni en la carpeta actual.\\n"
                f"Coloca vina.exe (o vina_1.2.7_win.exe) en esta carpeta o usa --vina-bin RUTA."
            )

    if not Path("{rec_file}").exists():
        sys.exit("Error: Falta el archivo del receptor '{rec_file}'.")

    print(f"Iniciando cribado virtual de {{len(lig_names)}} ligandos usando {{args.cpu}} CPUs...\\n")
    for i, name in enumerate(lig_names, 1):
        lig_in = Path("ligands") / f"{{name}}.pdbqt"
        lig_out = results_dir / f"{{name}}_out.pdbqt"
        log_out = results_dir / f"{{name}}.log"

        cmd = [
            vina_exe,
            "--config", "vina_config.txt",
            "--ligand", str(lig_in),
            "--out", str(lig_out),
            "--cpu", str(args.cpu),
        ]
        print(f"[{{i}}/{{len(lig_names)}}] Acoplando {{name}}...", end=" ", flush=True)
        res = subprocess.run(cmd, capture_output=True, text=True)
        log_out.write_text(res.stdout + "\\n" + res.stderr, encoding="utf-8")

        if res.returncode == 0:
            aff = parse_best_affinity(lig_out)
            print(f"OK ({{aff:.2f}} kcal/mol)" if aff is not None else "OK")
        else:
            print(f"ERROR (revisa {{log_out}})")

    summarize_results(lig_names, results_dir, Path("ranking_vina.csv"))


if __name__ == "__main__":
    main()
'''
    files["run_vina.py"] = run_vina_py

    # 4. Script SLURM Job Array (lee el mismo vina_config.txt)
    part_line = f"#SBATCH --partition={partition}\n" if partition else ""
    conc = max(1, min(int(max_concurrent), n_ligs))
    run_vina_hpc = f"""#!/usr/bin/env bash
{part_line}#SBATCH --job-name=vina_{pdb_name}
#SBATCH --array=1-{n_ligs}%{conc}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/vina_%A_%a.out
#SBATCH --error=logs/vina_%A_%a.err

set -euo pipefail

# Evitar boost::thread_resource_error en Vina 1.1.2 por stack unlimited
ulimit -s 8192

mkdir -p results logs

# Cargar módulo de AutoDock Vina (prioriza 1.2.x si existe en el clúster)
if command -v module &> /dev/null; then
    module purge
    module load AutoDock-Vina/1.2.5 2>/dev/null || \\
    module load AutoDock-Vina/1.2.3 2>/dev/null || \\
    module load AutoDock-Vina/1.1.2-linux_x86 2>/dev/null || \\
    module load autodock-vina 2>/dev/null || true
fi

LIG_NAME=$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" ligands_list.txt)
if [ -z "${{LIG_NAME}}" ]; then
    echo "No se encontró ligando para la tarea ${{SLURM_ARRAY_TASK_ID}}"
    exit 1
fi

SCRATCH_DIR="/scratch/${{USER}}/${{SLURM_ARRAY_JOB_ID}}_${{SLURM_ARRAY_TASK_ID}}"
mkdir -p "${{SCRATCH_DIR}}"
trap 'rm -rf "${{SCRATCH_DIR}}"' EXIT

cp "{rec_file}" vina_config.txt "ligands/${{LIG_NAME}}.pdbqt" "${{SCRATCH_DIR}}/"
cd "${{SCRATCH_DIR}}"

vina --config vina_config.txt \\
     --ligand "${{LIG_NAME}}.pdbqt" \\
     --out "${{LIG_NAME}}_out.pdbqt" \\
     --cpu "${{SLURM_CPUS_PER_TASK:-4}}" > "${{LIG_NAME}}.log" 2>&1

cp "${{LIG_NAME}}_out.pdbqt" "${{LIG_NAME}}.log" "${{SLURM_SUBMIT_DIR}}/results/"

# Generar ranking_vina.csv automáticamente cuando estén todos los ligandos listos
cd "${{SLURM_SUBMIT_DIR}}"
TOTAL_LIGS=$(wc -l < ligands_list.txt)
DONE_COUNT=$(find results -maxdepth 1 -name "*_out.pdbqt" | wc -l)

if [ "${{DONE_COUNT}}" -ge "${{TOTAL_LIGS}}" ]; then
    flock -n /tmp/vina_sum_${{SLURM_ARRAY_JOB_ID}}.lock python3 run_vina.py --summarize || true
fi
"""
    files["run_vina_hpc.sh"] = run_vina_hpc
    
    
    ipynb_file = f"{pdb_name}_Screening_Vina_Colab.ipynb"
    colab_ipynb = build_batch_vina_colab_notebook(
        pdb_name=pdb_name,
        n_ligands=n_ligs,
        cfg_file="vina_config.txt",
    )
    files[ipynb_file] = colab_ipynb
    

    # 5. Guía de ejecución (README.md)
    readme_batch = (
        f"# Cribado Virtual Multiligando con AutoDock Vina — BioDock Studio\n\n"
        f"## Contenido del paquete\n"
        f"- `{rec_file}`: Receptor preparado en formato PDBQT rígido.\n"
        f"- `ligands/*.pdbqt`: {n_ligs} ligandos protonados y listos para docking.\n"
        f"- `ligands_list.txt`: Índice ordenado de los ligandos.\n"
        f"- `vina_config.txt`: Coordenadas de la caja y parámetros de búsqueda (compartido por local y HPC).\n"
        f"- `{ipynb_file}`: Cuaderno Jupyter listo para ejecutar el cribado en **Google Colab**.\n"
        f"- `run_vina.py`: Orquestador para **PC local** (Windows/Linux/macOS) y generador de tabla de resultados.\n"
        f"- `run_vina_hpc.sh`: Script **SLURM Job Array** para ejecución paralela en clúster HPC.\n\n"
        f"---\n\n"
        f"## Opción A: Ejecución en Google Colab (sin instalación local ni HPC)\n"
        f"1. Abre [Google Colab](https://colab.research.google.com/) y sube el cuaderno **`{ipynb_file}`** (extraído de este ZIP).\n"
        f"2. Sube también este archivo **`.zip` completo** al panel de archivos de Colab (icono de carpeta a la izquierda).\n"
        f"3. Pulsa **Entorno de ejecución → Ejecutar todas** (`Ctrl+F9`).\n"
        f"4. Al finalizar se descargará **`{pdb_name}_screening_results.zip`** con `ranking_vina.csv` y todas las poses en `results/`.\n\n"
        f"---\n\n"
        f"## Opción B: Ejecución en PC local (Windows / Linux / macOS)\n"
        f"1. Asegúrate de tener `vina` y `python3` instalados y accesibles en tu terminal.\n"
        f"2. Descomprime este archivo ZIP y entra en la carpeta desde la terminal:\n"
        f"   ```bash\n"
        f"   python run_vina.py\n"
        f"   ```\n"
        f"   *(Opcional: usa `python run_vina.py --cpu 4` para fijar los núcleos por ligando).*\n"
        f"3. Al finalizar, encontrarás todas las poses en `results/` y la tabla ordenada por afinidad en **`ranking_vina.csv`**.\n\n"
        f"---\n\n"
        f"## Opción C: Ejecución en clúster HPC (SLURM)\n"
        f"1. Sube la carpeta descomprimida al clúster (p. ej. vía `scp` o `rsync`).\n"
        f"2. Crea las carpetas de salida y envía el *Job Array* a la cola:\n"
        f"   ```bash\n"
        f"   mkdir -p logs results\n"
        f"   sbatch run_vina_hpc.sh\n"
        f"   ```\n"
        f"3. Puedes vigilar el progreso con `squeue -u $USER`.\n"
        f"4. Cuando finalicen todas las tareas, si no se generó automáticamente, ejecuta:\n"
        f"   ```bash\n"
        f"   python run_vina.py --summarize\n"
        f"   ```\n"
        f"   Esto creará el archivo **`ranking_vina.csv`** ordenado de mejor a peor afinidad (kcal/mol).\n"
    )
    files["README.md"] = readme_batch
    
    return files


# --- BOLSILLO, SESIÓN PYMOL, RMSD Y VINA ---

HAS_PYMOL = importlib.util.find_spec("pymol") is not None


@st.cache_data(show_spinner=False)
def pocket_residues(protein_pdb, ligand_pdb, dist=5.0):
    """Residuos con algún átomo pesado a <= dist Å de algún átomo del ligando."""
    if not ligand_pdb or not ligand_pdb.strip():
        return []
    prot = PDB.PDBParser(QUIET=True).get_structure("p", io.StringIO(protein_pdb))
    lig = PDB.PDBParser(QUIET=True).get_structure("l", io.StringIO(ligand_pdb))
    p_atoms = [a for a in prot.get_atoms() if a.element != "H" and is_amino_acid(a.get_parent())]
    if not p_atoms:
        return []
    ns = PDB.NeighborSearch(p_atoms)
    found = {}
    for la in lig.get_atoms():
        if la.element == "H":
            continue
        for pa in ns.search(la.coord, float(dist)):
            r = pa.get_parent()
            found[(r.get_parent().id, r.get_id()[1], r.get_resname().strip())] = r
    out = []
    for (ch, num, name), r in sorted(found.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        atom = r["CA"] if "CA" in r else next(iter(r))
        out.append({"chain": ch, "resnum": int(num), "resname": name,
                    "xyz": tuple(float(x) for x in atom.coord)})
    return out


_PLIP_PSE_SCRIPT = r"""
import sys, os
outdir, path, key = sys.argv[1], sys.argv[2], sys.argv[3]
from openbabel import pybel
_orig = pybel.Molecule.write
def _safe(self, format="smi", filename=None, overwrite=False, opt=None):
    if format in ("inchikey", "inchi"):
        try:
            return _orig(self, format, filename, overwrite, opt)
        except Exception:
            return ""
    return _orig(self, format, filename, overwrite, opt)
pybel.Molecule.write = _safe
from plip.basic import config
config.PYMOL = True
config.SILENT = True
config.OUTPATH = outdir.rstrip("/") + "/"
config.BASEPATH = config.OUTPATH
from plip.structure.preparation import PDBComplex
from plip.basic.remote import VisualizerData
from plip.visualization.visualize import visualize_in_pymol
mol = PDBComplex()
mol.output_path = outdir
mol.load_pdb(path)
mol.analyze()
done = 0
for site in sorted(mol.interaction_sets):
    if site == key and len(mol.interaction_sets[site].interacting_res) > 0:
        visualize_in_pymol(VisualizerData(mol, site))
        done += 1
print("PSE_DONE", done)
"""


def build_pml(items, lig_sel, complex_name="complejo.pdb", session_name="interacciones.pse"):
    """Script de PyMOL que reproduce la visualización (respaldo cuando PyMOL no está instalado)."""
    py_colors = {"Puente de hidrógeno": "marine", "Contacto hidrofóbico": "gray70", "Puente salino": "yellow",
                 "Apilamiento π": "magenta", "Interacción π–catión": "orange", "Enlace de halógeno": "cyan",
                 "Puente de agua": "lightblue", "Coordinación metálica": "violet",
                 "Contacto polar (aprox.)": "marine", "Contacto hidrofóbico (aprox.)": "gray70"}
    lines = [f"load {complex_name}, complejo", "hide everything", "bg_color black",
             "show cartoon, polymer", "color gray70, polymer", f"select ligando, {lig_sel}",
             "show sticks, ligando", "util.cbag ligando", "set stick_radius, 0.2, ligando"]
    resi_sel = sorted({(it["chain"], it["resnum"]) for it in items})
    if resi_sel:
        parts = [f"(chain {c} and resi {n})" for c, n in resi_sel]
        lines += [f"select sitio, polymer and ({' or '.join(parts)})", "show sticks, sitio",
                  "util.cbac sitio", "label sitio and name CA, resn+resi"]
    for k, it in enumerate(items):
        col = py_colors.get(it["tipo"], "white")
        gname = {"Puente de hidrógeno": "HBonds", "Contacto hidrofóbico": "Hydrophobic",
                 "Puente salino": "SaltBridges", "Apilamiento π": "PiStacking",
                 "Interacción π–catión": "PiCation", "Enlace de halógeno": "HalogenBonds",
                 "Puente de agua": "WaterBridges", "Coordinación metálica": "MetalComplexes",
                 "Contacto polar (aprox.)": "PolarContacts",
                 "Contacto hidrofóbico (aprox.)": "HydrophobicApprox"}.get(it["tipo"], "Interactions")
        for j, (p1, p2) in enumerate(it["segs"]):
            a, b = f"ps_{k}_{j}a", f"ps_{k}_{j}b"
            lines += [f"pseudoatom {a}, pos=[{p1[0]:.3f},{p1[1]:.3f},{p1[2]:.3f}]",
                      f"pseudoatom {b}, pos=[{p2[0]:.3f},{p2[1]:.3f},{p2[2]:.3f}]",
                      f"distance {gname}, {a}, {b}", f"color {col}, {gname}",
                      f"set dash_color, {col}, {gname}", f"hide everything, {a} or {b}"]
    lines += ["set dash_gap, 0.3", "set dash_radius, 0.07", "set label_color, white", "set label_size, 14",
              "zoom ligando, 8", f"save {session_name}"]
    return "\n".join(lines) + "\n"


_PYMOL_CHECK = {}


def build_chimerax_cxc(items, lig_sel_cxc, complex_name="complejo.pdb"):
    """Script de comandos para UCSF ChimeraX (.cxc) que reproduce el complejo y las interacciones."""
    cx_colors = {
        "Puente de hidrógeno": "#4d9bff",
        "Contacto hidrofóbico": "#c8c8c8",
        "Puente salino": "#ffd166",
        "Apilamiento π": "#ff4fd8",
        "Interacción π–catión": "#ff9f43",
        "Enlace de halógeno": "#19e3c5",
        "Puente de agua": "#7fd1ff",
        "Coordinación metálica": "#c084fc",
        "Contacto polar (aprox.)": "#4d9bff",
        "Contacto hidrofóbico (aprox.)": "#c8c8c8",
    }
    lines = [
        f"open {complex_name}",
        "hide atoms",
        "cartoon",
        "color protein #b8bcc6 cartoons",
        f"select {lig_sel_cxc}",
        "show sel",
        "style sel stick",
        "color sel byhetero",
        "size sel stickRadius 0.22",
    ]
    resi_sel = sorted({(it["chain"], it["resnum"]) for it in items})
    if resi_sel:
        parts = [f"/{c}:{n}" for c, n in resi_sel]
        sel_str = " ".join(parts)
        lines += [
            f"select {sel_str}",
            "show sel",
            "style sel stick",
            "color sel byhetero",
            f"label ({sel_str}) & @CA text \"{{0.name}}{{0.number}}\" color white height 1.1",
        ]
    for k, it in enumerate(items):
        col = cx_colors.get(it["tipo"], "#ffffff")
        for j, (p1, p2) in enumerate(it["segs"]):
            lines.append(
                f"shape cylinder fromPoint {p1[0]:.3f},{p1[1]:.3f},{p1[2]:.3f} "
                f"toPoint {p2[0]:.3f},{p2[1]:.3f},{p2[2]:.3f} radius 0.06 color {col} "
                f"name inter_{k}_{j}"
            )
    lines += [
        "select clear",
        "set bgColor black",
        "lighting soft",
        "graphics silhouettes true width 1.5",
        f"view {lig_sel_cxc}",
    ]
    return "\n".join(lines) + "\n"


def render_3d_png_capture_button(filename: str, button_label: str = "📷 Descargar imagen PNG", key_suffix: str = "v"):
    """Botón HTML+JS que captura el canvas WebGL del visor 3D ACTIVO Y VISIBLE en la pestaña actual."""
    safe_fn = filename.replace('"', '').replace("'", "")
    html_code = f"""
    <div style="display:flex;align-items:center;gap:10px;margin:4px 0 8px 0;">
      <button id="btn_{key_suffix}" onclick="capture3D_{key_suffix}()"
        style="background:#1e3a5f;color:white;border:none;border-radius:6px;padding:7px 14px;
               font-size:13px;font-weight:600;cursor:pointer;font-family:sans-serif;
               box-shadow:0 1px 3px rgba(0,0,0,0.2);">
        {button_label}
      </button>
      <span id="msg_{key_suffix}" style="font-size:12px;color:#555;font-family:sans-serif;"></span>
    </div>
    <script>
    function capture3D_{key_suffix}() {{
      const msg = document.getElementById("msg_{key_suffix}");
      try {{
        const iframes = window.parent.document.querySelectorAll("iframe");
        let targetCanvas = null;
        for (const ifr of iframes) {{
          try {{
            // Ignorar iframes ocultos de otras pestañas de Streamlit
            if (ifr.offsetParent === null) continue;
            const rect = ifr.getBoundingClientRect();
            if (rect.width <= 0 || rect.height <= 200) continue;

            const win = ifr.contentWindow;
            const cvs = win.document.querySelector("canvas");
            if (cvs && cvs.width >= 600) {{
              targetCanvas = cvs;
              break;
            }}
          }} catch(e) {{}}
        }}
        if (!targetCanvas) {{
          msg.textContent = "⚠️ No se detectó el visor 3D activo.";
          return;
        }}
        const dataURL = targetCanvas.toDataURL("image/png");
        const a = document.createElement("a");
        a.href = dataURL;
        a.download = "{safe_fn}";
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
        msg.textContent = "✅ Descargado: {safe_fn}";
      }} catch (err) {{
        msg.textContent = "❌ Error al capturar: " + err.message;
      }}
    }}
    </script>
    """
    components.html(html_code, height=46)


def pymol_module_status():
    """(ok, mensaje): ¿se puede importar realmente el motor de PyMOL? (find_spec no basta: en Windows
    el paquete puede estar instalado y fallar al cargar sus DLL)."""
    if "r" in _PYMOL_CHECK:
        return _PYMOL_CHECK["r"]
    if importlib.util.find_spec("pymol") is None:
        res = (False, "el módulo `pymol` no está instalado (`pip install pymol-open-source`).")
    else:
        try:
            r = subprocess.run([sys.executable, "-c", "import pymol._cmd"], capture_output=True,
                               text=True, timeout=90)
            if r.returncode == 0:
                res = (True, "")
            else:
                lines = (r.stderr or r.stdout).strip().splitlines()
                err = lines[-1][:220] if lines else "error desconocido"
                hint = ""
                if "DLL" in err:
                    hint = (" En Windows suele faltar «Microsoft Visual C++ Redistributable» (x64, 2015-2022) "
                            "o hay una incompatibilidad con tu versión de Python; la vía más fiable es un entorno "
                            "conda-forge (`conda install -c conda-forge pymol-open-source`).")
                res = (False, f"el módulo `pymol` está instalado pero no carga ({err}).{hint}")
        except Exception as e:
            res = (False, f"no se pudo comprobar PyMOL ({str(e)[:120]}).")
    _PYMOL_CHECK["r"] = res
    return res


def find_pymol_exe(custom=""):
    """Ejecutable de PyMOL instalado (para crear el .pse con un script cuando el módulo Python no carga)."""
    cands = []
    if custom and custom.strip():
        cands.append(custom.strip().strip('"'))
    cands += ["pymol", "pymol.exe", "PyMOLWin.exe"]
    if os.name == "nt":
        for base in (os.environ.get("ProgramFiles"), os.environ.get("ProgramFiles(x86)"),
                     os.environ.get("LOCALAPPDATA"), os.environ.get("ProgramData")):
            if base:
                cands += glob.glob(os.path.join(base, "PyMOL*", "PyMOLWin.exe"))
                cands += glob.glob(os.path.join(base, "*", "PyMOL*", "PyMOLWin.exe"))
    for c in cands:
        path = c if os.path.isfile(c) else shutil.which(c)
        if path:
            return path
    return None


def pymol_ui(prefix):
    """Estado de PyMOL en la interfaz; devuelve la ruta opcional del ejecutable."""
    ok, msg = pymol_module_status()
    if ok:
        st.caption("PyMOL: ✅ módulo Python operativo (la sesión .pse la crea PLIP).")
        return ""
    st.caption("PyMOL: ⚠️ " + msg)
    custom = st.text_input("Ruta del ejecutable de PyMOL (opcional)", key=f"{prefix}_pymol_exe",
                           help="Si tienes PyMOL instalado (p. ej. PyMOLWin.exe), la app lo usa para crear el .pse "
                                "a partir de un script con las interacciones (colores y estilo propios de la app).")
    exe = find_pymol_exe(custom)
    st.caption(f"Ejecutable de PyMOL: {exe}" if exe else
               "No se encontró ningún ejecutable de PyMOL: se entregará un ZIP con el script .pml.")
    return custom


def export_pymol_session(complex_pdb, key, items, lig_sel, pymol_exe=""):
    """(bytes, nombre, descripción). 1) .pse real de PLIP (módulo pymol); 2) .pse creado con el ejecutable de
    PyMOL a partir de un script; 3) ZIP con complejo + .pml."""
    notes = []
    mod_ok, mod_msg = pymol_module_status()
    if mod_ok and HAS_PLIP:
        try:
            with tempfile.TemporaryDirectory() as td:
                path = os.path.join(td, "complejo.pdb")
                with open(path, "w") as f:
                    f.write(complex_pdb)
                proc = subprocess.run([sys.executable, "-c", _PLIP_PSE_SCRIPT, td, path, key],
                                      capture_output=True, text=True, timeout=600, cwd=td)
                pses = [f for f in os.listdir(td) if f.endswith(".pse")]
                if proc.returncode == 0 and pses:
                    with open(os.path.join(td, pses[0]), "rb") as f:
                        return f.read(), pses[0], "Sesión de PyMOL generada por PLIP (.pse)."
                notes.append("PLIP/PyMOL no pudo crear el .pse: " + (proc.stderr or proc.stdout).strip()[-150:])
        except Exception as e:
            notes.append(f"PLIP/PyMOL falló: {str(e)[:150]}")
    elif not mod_ok:
        notes.append(mod_msg[0].upper() + mod_msg[1:])

    pml = build_pml(items, lig_sel)
    exe = find_pymol_exe(pymol_exe)
    if exe:
        try:
            with tempfile.TemporaryDirectory() as td:
                with open(os.path.join(td, "complejo.pdb"), "w") as f:
                    f.write(complex_pdb)
                with open(os.path.join(td, "interacciones.pml"), "w") as f:
                    f.write(pml)
                subprocess.run([exe, "-cq", "interacciones.pml"], cwd=td, capture_output=True, text=True,
                               timeout=300)
                pse_path = os.path.join(td, "interacciones.pse")
                if os.path.exists(pse_path):
                    with open(pse_path, "rb") as f:
                        return (f.read(), "interacciones.pse",
                                " ".join(notes) + " Sesión creada con tu PyMOL a partir de un script con las "
                                "interacciones de PLIP (colores y estilo propios de la app, no los de PLIP).")
                notes.append("El ejecutable de PyMOL no generó el .pse.")
        except Exception as e:
            notes.append(f"Fallo al ejecutar PyMOL: {str(e)[:120]}")
    elif mod_ok is False:
        notes.append("No se encontró un ejecutable de PyMOL.")

    zbytes = zip_files({"complejo.pdb": complex_pdb, "interacciones.pml": pml,
                        "LEEME.txt": "Abre PyMOL en esta carpeta y ejecuta:  pymol interacciones.pml\n"
                                     "Se crea interacciones.pse con el complejo y las interacciones.\n"})
    return (zbytes, "interacciones_pymol.zip",
            " ".join(notes) + " Se entrega un ZIP: ejecuta `pymol interacciones.pml` para obtener el .pse.")


def _skeleton(mol):
    """Átomos pesados y enlaces simples (sin órdenes): permite comparar grafos de distinta procedencia."""
    import numpy as np
    heavy = heavy_atoms(mol)
    rw = Chem.RWMol()
    for a in heavy.GetAtoms():
        rw.AddAtom(Chem.Atom(a.GetAtomicNum()))
    for b in heavy.GetBonds():
        rw.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    conf = heavy.GetConformer()
    xyz = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                    for i in range(heavy.GetNumAtoms())])
    return m, xyz


def ligand_rmsd(pose, ref):
    """RMSD de átomos pesados SIN alinear (misma referencia espacial), con simetría molecular.
    Devuelve (rmsd | None, nota)."""
    import numpy as np
    pm, pxyz = _skeleton(pose)
    rm, rxyz = _skeleton(ref)
    if pm.GetNumAtoms() != rm.GetNumAtoms():
        return None, f"distinto nº de átomos pesados (pose {pm.GetNumAtoms()}, referencia {rm.GetNumAtoms()})"
    matches = pm.GetSubstructMatches(rm, uniquify=False, maxMatches=20000, useChirality=False)
    if matches:
        best = min(float(np.sqrt(((pxyz[list(m)] - rxyz) ** 2).sum(axis=1).mean())) for m in matches)
        return best, "exacto (con simetría)"
    try:   # respaldo: emparejamiento óptimo por elemento (no respeta el grafo; es una cota inferior)
        from scipy.optimize import linear_sum_assignment
        p_el = [a.GetAtomicNum() for a in pm.GetAtoms()]
        r_el = [a.GetAtomicNum() for a in rm.GetAtoms()]
        tot = 0.0
        for el in set(r_el):
            ri = [i for i, e in enumerate(r_el) if e == el]
            pi = [i for i, e in enumerate(p_el) if e == el]
            if len(ri) != len(pi):
                return None, "composición distinta entre pose y referencia"
            cost = ((rxyz[ri][:, None, :] - pxyz[pi][None, :, :]) ** 2).sum(axis=2)
            r_, c_ = linear_sum_assignment(cost)
            tot += cost[r_, c_].sum()
        return float(np.sqrt(tot / len(r_el))), "aproximado (por elemento; los grafos no coinciden)"
    except Exception:
        return None, "los grafos de la pose y la referencia no coinciden"


# --- Ki ESTIMADA, RUNS INDEPENDIENTES Y CLÚSTERES (estilo AutoDock4) ---

R_KCAL = 0.0019872041    # kcal/(mol·K)


def ki_from_affinity(dg, temp=298.15):
    """Constante de inhibición estimada (M): Ki = exp(ΔG / RT), con ΔG en kcal/mol."""
    return math.exp(float(dg) / (R_KCAL * temp))


def format_ki(dg, temp=298.15):
    if dg is None:
        return "—"
    ki = ki_from_affinity(dg, temp)
    if ki >= 1.0:
        return "> 1 M"
    for unit, f in (("mM", 1e-3), ("µM", 1e-6), ("nM", 1e-9)):
        if ki >= f:
            return f"{ki / f:.3g} {unit}"
    return f"{ki / 1e-12:.3g} pM"


_CLUSTER_RE = re.compile(r"REMARK CLUSTER\s+(\d+)\s+(\d+)")
_AD_EL = {"A": "C", "NA": "N", "NS": "N", "OA": "O", "OS": "O", "SA": "S", "HD": "H", "HS": "H"}


def parse_cluster_remarks(text):
    parts = re.split(r"^MODEL", text, flags=re.M)
    chunks = parts[1:] if len(parts) > 1 else [text]
    out = []
    for c in chunks:
        m = _CLUSTER_RE.search(c)
        out.append((int(m.group(1)), int(m.group(2))) if m else (None, None))
    return out


def split_pdbqt_models(text):
    models = re.findall(r"MODEL\s+\d+\s*\n(.*?)ENDMDL", text, flags=re.S)
    return models if models else [text]


def _model_heavy(block):
    """[(elemento, x, y, z)] de los átomos pesados de un bloque PDBQT."""
    atoms = []
    for l in block.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            t = l.split()[-1]
            el = _AD_EL.get(t, t.capitalize())
            if el.startswith("H") and len(el) == 1:
                continue
            atoms.append((el, float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return atoms


def rmsd_bounds(a, b):
    """(l.b., u.b.) de la pose `a` respecto a la referencia `b`. u.b.: átomo con átomo (mismo orden);
    l.b.: cada átomo con el átomo más cercano del mismo elemento. Ambos en Å, solo átomos pesados."""
    import numpy as np
    if not a or len(a) != len(b):
        return None, None
    A = np.array([x[1:] for x in a])
    B = np.array([x[1:] for x in b])
    ub = float(np.sqrt(((A - B) ** 2).sum(axis=1).mean()))
    tot = 0.0
    for i, (el, *_rest) in enumerate(a):
        idx = [j for j, y in enumerate(b) if y[0] == el] or list(range(len(b)))
        tot += float(((B[idx] - A[i]) ** 2).sum(axis=1).min())
    return float(np.sqrt(tot / len(a))), ub


_VINA_WORKER = r"""
import sys
rec, lig, out = sys.argv[1:4]
cx, cy, cz, sx, sy, sz = [float(x) for x in sys.argv[4:10]]
seed, scoring = int(sys.argv[10]), sys.argv[11]
from vina import Vina
v = Vina(sf_name=scoring, seed=seed, cpu=1, verbosity=0)
v.set_receptor(rec)
v.set_ligand_from_file(lig)
v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])
v.dock(exhaustiveness=1, n_poses=1)
v.write_poses(out, n_poses=1, overwrite=True)
"""

def pose_rows(poses, rmsds=None):
    """Filas de la tabla de poses: afinidad, Ki estimada, clúster/runs y RMSD."""
    rows = []
    for k, p in enumerate(poses):
        sc = p["score"]
        cn, rn = p.get("cluster_n"), p.get("runs")
        row = {"Pose": k + 1, "Afinidad (kcal/mol)": sc, "Ki estimada": format_ki(sc),
               "Nº conf. en clúster": "—" if cn is None else str(cn),
               "Runs totales": "—" if rn is None else str(rn),
               "RMSD l.b. (vs pose 1)": p["rmsd_lb"], "RMSD u.b. (vs pose 1)": p["rmsd_ub"]}
        if rmsds is not None:
            v = rmsds[k] if k < len(rmsds) else None
            row["RMSD vs cristal (Å)"] = None if v is None else round(v, 2)
            row["≤ 2 Å"] = "✅" if v is not None and v <= 2.0 else "❌"
        rows.append(row)
    return rows



# --- EXPORTACIÓN A GROMACS ---

# Este código viaja tal cual dentro del paquete (prepare_system.py): la app y el script del usuario usan la misma lógica.
_GMX_HELPERS = r"""
import json
import os
import re
import sys


def amberize_pdb(pdb_text):
    '''Renombra residuos según los H presentes (salida de PDB2PQR/PROPKA) con la nomenclatura AMBER de GROMACS.'''
    res_atoms = {}
    for l in pdb_text.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            key = (l[21], l[22:27])
            res_atoms.setdefault(key, (l[17:20].strip(), set()))[1].add(l[12:16].strip())
    new_name, changes = {}, {}
    for key, (rn, atoms) in res_atoms.items():
        nn = rn
        if rn == "HIS":
            hd, he = "HD1" in atoms, "HE2" in atoms
            nn = "HIP" if hd and he else "HID" if hd else "HIE" if he else "HIS"
        elif rn == "ASP" and "HD2" in atoms:
            nn = "ASH"
        elif rn == "GLU" and "HE2" in atoms:
            nn = "GLH"
        elif rn == "LYS" and {"HZ1", "HZ2"} <= atoms and "HZ3" not in atoms:
            nn = "LYN"
        if nn != rn:
            new_name[key] = nn
            changes[nn] = changes.get(nn, 0) + 1
    out = []
    for l in pdb_text.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            key = (l[21], l[22:27])
            if key in new_name:
                l = l[:17] + f"{new_name[key]:>3s}" + l[20:]
        out.append(l)
    return "\n".join(out) + "\n", changes


def parse_gro(text):
    lines = text.rstrip("\n").splitlines()
    n = int(lines[1].strip())
    return lines[0], lines[2:2 + n], lines[2 + n]


def _safe_last_resnum(atom_lines):
    if not atom_lines:
        return 0
    m = re.search(r"\d+", atom_lines[-1][:5])
    return int(m.group()) if m else 0


def _format_gro_line(resnum, resname, atomname, atom_serial, x_nm, y_nm, z_nm):
    rn = (str(resname).strip() or "MOL")[:5]
    an = (str(atomname).strip() or "X")[:5]
    return f"{int(resnum) % 100000:5d}{rn:<5s}{an:>5s}{int(atom_serial) % 100000:5d}{float(x_nm):8.3f}{float(y_nm):8.3f}{float(z_nm):8.3f}"


def _extract_coords_from_pdb(pdb_text, resname=""):
    '''Extrae coordenadas (x, y, z en nm) y nombres de átomo de un PDB (opcionalmente filtrado por residuo).'''
    target_res = (resname or "").strip().upper()
    coords = []
    for line in (pdb_text or "").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            rn = line[17:20].strip().upper()
            if target_res and rn and rn != target_res:
                continue
            an = line[12:16].strip() or "X"
            try:
                x_nm = float(line[30:38]) / 10.0
                y_nm = float(line[38:46]) / 10.0
                z_nm = float(line[46:54]) / 10.0
            except ValueError:
                continue
            coords.append((an, x_nm, y_nm, z_nm))
    return coords


def merge_gro(protein_gro, ligand_gro, lig_resname="LIG"):
    '''Une las coordenadas del ligando a las de la proteína (caja de la proteína) y renumera los átomos.'''
    t1, a1, box1 = parse_gro(protein_gro)
    _t2, a2, _box2 = parse_gro(ligand_gro)
    lig_res = (lig_resname or (a2[0][5:10].strip() if a2 else "") or "LIG")[:5]
    last_res = _safe_last_resnum(a1)
    out, serial = [], 0
    for l in a1:
        serial += 1
        out.append(l[:15] + f"{serial % 100000:5d}" + l[20:])
    for l in a2:
        serial += 1
        out.append(f"{(last_res + 1) % 100000:5d}{lig_res:<5s}{l[10:15]}{serial % 100000:5d}{l[20:]}")
    return f"{t1}\n{len(out):5d}\n" + "\n".join(out) + f"\n{box1}\n"


def append_molecules_to_gro(base_gro, blocks):
    '''
    Añade bloques de moléculas al final de un .gro conservando la caja original y renumerando átomos.
    Cada bloque puede ser:
      - (resname, count, gro_atom_lines)
      - (resname, count, gro_atom_lines, per_line_res)
    '''
    title, atoms, box = parse_gro(base_gro)
    out = []
    serial = 0
    last_res = 0
    for l in atoms:
        serial += 1
        out.append(l[:15] + f"{serial % 100000:5d}" + l[20:])
        m = re.search(r"\d+", l[:5])
        if m:
            last_res = int(m.group())

    for block in blocks:
        if len(block) == 4:
            resname, count, mol_lines, per_line_res = block
        else:
            resname, count, mol_lines = block
            per_line_res = False

        rn = (str(resname).strip() or "MOL")[:5]
        for _ in range(max(1, int(count))):
            if per_line_res:
                for ml in mol_lines:
                    last_res += 1
                    serial += 1
                    if len(ml) >= 44:
                        out.append(f"{last_res % 100000:5d}{rn:<5s}{ml[10:15]}{serial % 100000:5d}{ml[20:]}")
                    else:
                        out.append(_format_gro_line(last_res, rn, "X", serial, 0.0, 0.0, 0.0))
            else:
                last_res += 1
                for ml in mol_lines:
                    serial += 1
                    if len(ml) >= 44:
                        out.append(f"{last_res % 100000:5d}{rn:<5s}{ml[10:15]}{serial % 100000:5d}{ml[20:]}")
                    else:
                        out.append(_format_gro_line(last_res, rn, "X", serial, 0.0, 0.0, 0.0))

    return f"{title}\n{len(out):5d}\n" + "\n".join(out) + f"\n{box}\n"


def normalize_ligand_itp(itp_text, lig_resname="LIG", posre_name=None):
    '''Normaliza el residuo del ligando y añade restricciones de posición bajo -DPOSRES (idempotente).'''
    res_clean = re.sub(r"[^A-Za-z0-9]", "", (lig_resname or "LIG").upper())[:3] or "LIG"
    posre_file = posre_name or f"posre_{res_clean}.itp"
    out, in_atoms = [], False
    for l in itp_text.splitlines():
        s = l.strip()
        if s.startswith("["):
            in_atoms = s.replace(" ", "").lower().startswith("[atoms]")
        elif in_atoms and s and not s.startswith(";"):
            p = l.split()
            if len(p) >= 8 and p[0].isdigit():
                l = re.sub(r"^(\s*\d+\s+\S+\s+\d+\s+)(\S+)", lambda m: m.group(1) + res_clean, l, count=1)
        out.append(l)
    text = "\n".join(out)
    if f'#include "{posre_file}"' not in text:
        text += (
            f"\n\n; Restricciones de posición de {res_clean} (átomos pesados)\n#ifdef POSRES\n"
            f'#include "{posre_file}"\n#endif\n'
        )
    return text if text.endswith("\n") else text + "\n"


def _insert_molecule_entry(text, mol_name, count):
    entry = f"{mol_name:<18s}{int(count)}"
    if re.search(rf"^\s*{re.escape(mol_name)}\s+\d+\s*$", text, flags=re.M):
        return text
    if not re.search(r"^\s*\[\s*molecules\s*\]\s*$", text, flags=re.M):
        return text.rstrip("\n") + f"\n{entry}\n"

    lines = text.splitlines()
    out = []
    in_mol = False
    inserted = False
    for line in lines:
        s = line.strip()
        if re.match(r"^\[\s*molecules\s*\]$", s):
            in_mol = True
            out.append(line)
            continue
        if in_mol and s.startswith("[") and s.endswith("]"):
            if not inserted:
                out.append(entry)
                inserted = True
            in_mol = False
        out.append(line)
    if not inserted:
        out.append(entry)
    return "\n".join(out) + ("\n" if text.endswith("\n") else "")


def patch_topology(top_text, itp_name="LIG_GMX.itp", mol_name="LIG", count=1):
    '''Incluye el itp tras el campo de fuerzas y añade la molécula a [ molecules ] (idempotente).'''
    text = top_text
    if f'#include "{itp_name}"' not in text:
        out, inserted = [], False
        for l in text.splitlines():
            out.append(l)
            if not inserted and "forcefield.itp" in l and l.strip().startswith("#include"):
                out += ["", f"; Topología de {mol_name}", f'#include "{itp_name}"']
                inserted = True
        if not inserted:
            raise ValueError("No se encontró el #include del campo de fuerzas en topol.top")
        text = "\n".join(out) + "\n"
    return _insert_molecule_entry(text, mol_name, count)


def add_cofactors_to_system(base_gro_text, top_text, cof_dir="cofactors_hpc"):
    '''
    Integra cofactores orgánicos (desde <cof_dir>/<MOL>.acpype/<MOL>_GMX.gro y _GMX.itp)
    e iones monoatómicos (desde <cof_dir>/<ION>.itp y su PDB si existe) en base_gro y topol.top.
    '''
    clean_dir = (cof_dir or "cofactors_hpc").strip("/ ")
    if not os.path.isdir(clean_dir):
        return base_gro_text, top_text

    readme_path = os.path.join(clean_dir, "README_COFACTORES.txt")
    counts_from_readme = {}
    if os.path.isfile(readme_path):
        with open(readme_path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                m = re.match(r"^\s*([A-Za-z0-9_+-]+)\s+(\d+)\s*$", line)
                if m:
                    counts_from_readme[m.group(1).upper()] = int(m.group(2))

    gro_blocks = []
    itp_and_mols = []
    seen_mols = set()

    # 1) Cofactores orgánicos parametrizados con ACPYPE
    for entry in sorted(os.listdir(clean_dir)):
        if entry.endswith(".acpype"):
            acp_dir = os.path.join(clean_dir, entry)
            if not os.path.isdir(acp_dir):
                continue
            mol_base = entry[:-7].upper()
            itp_cand = os.path.join(acp_dir, f"{mol_base}_GMX.itp")
            gro_cand = os.path.join(acp_dir, f"{mol_base}_GMX.gro")
            if not os.path.isfile(itp_cand):
                itps = [f for f in os.listdir(acp_dir) if f.endswith("_GMX.itp")]
                if itps:
                    itp_cand = os.path.join(acp_dir, itps[0])
            if not os.path.isfile(gro_cand):
                gros = [f for f in os.listdir(acp_dir) if f.endswith("_GMX.gro")]
                if gros:
                    gro_cand = os.path.join(acp_dir, gros[0])

            if os.path.isfile(itp_cand) and os.path.isfile(gro_cand):
                with open(itp_cand, encoding="utf-8", errors="replace") as fh:
                    itp_txt = fh.read()
                m_type = re.search(r"^\s*\[\s*moleculetype\s*\]\s*\n\s*;\s*name\s+nrexcl\s*\n\s*([A-Za-z0-9_+-]+)", itp_txt, flags=re.M)
                if not m_type:
                    m_type = re.search(r"^\s*\[\s*moleculetype\s*\]\s*\n(?:\s*;[^\n]*\n)*\s*([A-Za-z0-9_+-]+)", itp_txt, flags=re.M)
                mol_name = (m_type.group(1) if m_type else mol_base).upper()

                with open(gro_cand, encoding="utf-8", errors="replace") as fh:
                    _, mol_atoms, _ = parse_gro(fh.read())

                cnt = counts_from_readme.get(mol_name, counts_from_readme.get(mol_base, 1))
                rel_itp = os.path.relpath(itp_cand, ".").replace("\\", "/")
                gro_blocks.append((mol_name, cnt, mol_atoms))
                if mol_name not in seen_mols:
                    itp_and_mols.append((rel_itp, mol_name, cnt))
                    seen_mols.add(mol_name)

    # 2) Iones monoatómicos con .itp directo en cofactors_hpc/
    for fname in sorted(os.listdir(clean_dir)):
        if fname.endswith(".itp"):
            ion_itp_path = os.path.join(clean_dir, fname)
            with open(ion_itp_path, encoding="utf-8", errors="replace") as fh:
                ion_txt = fh.read()
            m_type = re.search(r"^\s*\[\s*moleculetype\s*\]\s*\n(?:\s*;[^\n]*\n)*\s*([A-Za-z0-9_+-]+)", ion_txt, flags=re.M)
            ion_name = (m_type.group(1) if m_type else fname[:-4]).upper()
            if ion_name in seen_mols:
                continue

            atom_name = ion_name[:2] or "ION"
            m_at = re.search(r"^\s*\[\s*atoms\s*\]\s*\n(?:\s*;[^\n]*\n)*\s*\d+\s+\S+\s+\d+\s+\S+\s+([A-Za-z0-9_+-]+)", ion_txt, flags=re.M)
            if m_at:
                atom_name = m_at.group(1)

            cnt = max(1, int(counts_from_readme.get(ion_name, 1)))
            coords = []
            for cand_pdb in (f"{ion_name}_H.pdb", f"{ion_name}.pdb"):
                p_path = os.path.join(clean_dir, cand_pdb)
                if os.path.isfile(p_path):
                    with open(p_path, encoding="utf-8", errors="replace") as pfh:
                        coords = _extract_coords_from_pdb(pfh.read(), resname=ion_name)
                    break

            ion_lines = []
            if coords:
                for idx_c, (an, x_nm, y_nm, z_nm) in enumerate(coords[:cnt], start=1):
                    ion_lines.append(_format_gro_line(idx_c, ion_name, an or atom_name, idx_c, x_nm, y_nm, z_nm))
                if len(ion_lines) < cnt:
                    last_c = coords[-1]
                    for idx_c in range(len(ion_lines) + 1, cnt + 1):
                        ion_lines.append(_format_gro_line(idx_c, ion_name, atom_name, idx_c, last_c[1], last_c[2], last_c[3]))
            else:
                for idx_c in range(1, cnt + 1):
                    ion_lines.append(_format_gro_line(idx_c, ion_name, atom_name, idx_c, 0.0, 0.0, 0.0))

            rel_itp = os.path.relpath(ion_itp_path, ".").replace("\\", "/")
            # Cada línea de ion_lines es una copia independiente del ion monoatómico -> resnr correlativo
            gro_blocks.append((ion_name, 1, ion_lines, True))
            itp_and_mols.append((rel_itp, ion_name, cnt))
            seen_mols.add(ion_name)

    out_gro = append_molecules_to_gro(base_gro_text, gro_blocks) if gro_blocks else base_gro_text
    out_top = top_text
    for rel_itp, mol_name, cnt in itp_and_mols:
        out_top = patch_topology(out_top, itp_name=rel_itp, mol_name=mol_name, count=cnt)

    return out_gro, out_top


def _infer_lig_name(lig_gro_text, itp_path_str):
    _, a2, _ = parse_gro(lig_gro_text)
    if a2:
        rn = a2[0][5:10].strip()
        if rn:
            return re.sub(r"[^A-Za-z0-9]", "", rn.upper())[:3] or "LIG"
    base = itp_path_str.rsplit("/", 1)[-1]
    if base.endswith("_GMX.itp"):
        cand = base[:-8]
        if cand:
            return re.sub(r"[^A-Za-z0-9]", "", cand.upper())[:3] or "LIG"
    return "LIG"


def main(argv):
    if len(argv) >= 6 and argv[0] == "merge":
        _, pro_gro, lig_gro, top, lig_itp, out_gro = argv[:6]
        lig_name = argv[6] if len(argv) >= 7 else None
        pg, lg = open(pro_gro).read(), open(lig_gro).read()
        top_t, itp_t = open(top).read(), open(lig_itp).read()
        resolved_name = re.sub(r"[^A-Za-z0-9]", "", (lig_name or _infer_lig_name(lg, lig_itp)).upper())[:3] or "LIG"
        itp_basename = lig_itp.rsplit("/", 1)[-1]
        open(out_gro, "w").write(merge_gro(pg, lg, lig_resname=resolved_name))
        open(lig_itp, "w").write(normalize_ligand_itp(itp_t, lig_resname=resolved_name, posre_name=f"posre_{resolved_name}.itp"))
        open(top, "w").write(patch_topology(top_t, itp_name=itp_basename, mol_name=resolved_name, count=1))
        print("Complejo escrito en", out_gro)
    elif len(argv) >= 4 and argv[0] == "add-cofactors":
        _, base_gro, top, out_gro = argv[:4]
        cof_dir = argv[4] if len(argv) >= 5 else "cofactors_hpc"
        bg = open(base_gro, encoding="utf-8", errors="replace").read()
        tt = open(top, encoding="utf-8", errors="replace").read()
        new_gro, new_top = add_cofactors_to_system(bg, tt, cof_dir=cof_dir)
        open(out_gro, "w", encoding="utf-8").write(new_gro)
        open(top, "w", encoding="utf-8").write(new_top)
        print("Cofactores integrados en", out_gro, "y", top)
    else:
        print("Uso:")
        print("  python3 prepare_system.py merge proteina.gro ligando.gro topol.top LIG_GMX.itp complejo.gro [RESNAME]")
        print("  python3 prepare_system.py add-cofactors base.gro topol.top salida.gro [cofactors_hpc]")


if __name__ == "__main__":
    main(sys.argv[1:])
"""

_GMX_NS = {"__name__": "gmx_helpers"}
exec(_GMX_HELPERS, _GMX_NS)
amberize_pdb = _GMX_NS["amberize_pdb"]
merge_gro = _GMX_NS["merge_gro"]
normalize_ligand_itp = _GMX_NS["normalize_ligand_itp"]
patch_topology = _GMX_NS["patch_topology"]

GMX_AMBER_FFS = ["amber99sb-ildn", "amber99sb", "amber03", "amber99", "amber96", "amber94"]
GMX_WATERS = {"tip3p": "spc216.gro", "spce": "spc216.gro", "tip4p": "tip4p.gro", "tip4pew": "tip4p.gro"}


def mdp_files(
    temp=300.0,
    pres=1.0,
    dt=0.002,
    em_steps=5000,
    nvt_ps=100.0,
    npt_ps=100.0,
    prod_ns=10.0,
    out_ps=10.0,
    grp="Protein_LIG",
    rc=1.0,
    tc_grp=None,
):
    """Parámetros .mdp de todas las fases (dt en ps; tiempos en ps/ns)."""
    resolved_tc_grp = tc_grp or grp or "Protein"
    common = f"""; Interacciones no enlazantes (PME + Verlet)
cutoff-scheme            = Verlet
nstlist                  = 20
coulombtype              = PME
rcoulomb                 = {rc:g}
pme_order                = 4
fourierspacing           = 0.16
vdwtype                  = Cut-off
vdw-modifier             = Potential-shift
rvdw                     = {rc:g}
DispCorr                 = EnerPres
pbc                      = xyz
"""
    constr = """; Restricciones
constraints              = h-bonds
constraint_algorithm     = lincs
lincs_iter               = 1
lincs_order              = 4
"""
    tc = f"""; Termostato
tcoupl                   = V-rescale
tc-grps                  = {resolved_tc_grp} Water_and_ions
tau_t                    = 0.1     0.1
ref_t                    = {temp:g}   {temp:g}
"""

    def steps(ps):
        return max(int(round(ps / dt)), 1)

    return {
        "ions.mdp": f"""; Solo para generar el .tpr que usa genion
integrator               = steep
emtol                    = 1000.0
emstep                   = 0.01
nsteps                   = 50000
{common}""",
        "em.mdp": f"""; Minimización de energía (máxima pendiente)
integrator               = steep
emtol                    = 1000.0
emstep                   = 0.01
nsteps                   = {int(em_steps)}
nstenergy                = 500
nstlog                   = 500
{common}""",
        "nvt.mdp": f"""; Equilibración NVT con restricciones de posición (soluto + ligandos si aplican)
define                   = -DPOSRES
integrator               = md
dt                       = {dt:g}
nsteps                   = {steps(nvt_ps)}
nstenergy                = 500
nstlog                   = 500
continuation             = no
{constr}{common}{tc}pcoupl                   = no
gen_vel                  = yes
gen_temp                 = {temp:g}
gen_seed                 = -1
""",
        "npt.mdp": f"""; Equilibración NPT con restricciones de posición (C-rescale, requiere GROMACS >= 2021)
define                   = -DPOSRES
integrator               = md
dt                       = {dt:g}
nsteps                   = {steps(npt_ps)}
nstenergy                = 500
nstlog                   = 500
continuation             = yes
{constr}{common}{tc}pcoupl                   = C-rescale
pcoupltype               = isotropic
tau_p                    = 2.0
ref_p                    = {pres:g}
compressibility          = 4.5e-5
refcoord_scaling         = com
gen_vel                  = no
""",
        "md.mdp": f"""; Producción (sin restricciones)
integrator               = md
dt                       = {dt:g}
nsteps                   = {steps(prod_ns * 1000.0)}
nstenergy                = 5000
nstlog                   = 5000
nstxout-compressed       = {steps(out_ps)}
compressed-x-grps        = System
continuation             = yes
{constr}{common}{tc}pcoupl                   = Parrinello-Rahman
pcoupltype               = isotropic
tau_p                    = 2.0
ref_p                    = {pres:g}
compressibility          = 4.5e-5
gen_vel                  = no
""",
    }


def mol_to_mol2_sdf(mol):
    """Molécula RDKit con H -> (mol2, sdf, carga neta) mediante Open Babel."""
    molblock = Chem.MolToMolBlock(mol)
    ob = pybel.readstring("mol", molblock)
    net = int(sum(a.formalcharge for a in ob.atoms))
    return ob.write("mol2"), ob.write("sdf"), net, len(ob.atoms)


def build_gmx_script(
    p,
    has_ligand,
    net_charge,
    job_name="gmx_md",
    ligands=None,
    organic_cofactors=None,
    ions=None,
    cofactors_dir="cofactors_hpc",
    cof_charge_method="bcc",
    cof_atom_type="gaff2",
):
    import re

    organic_cofactors = list(organic_cofactors or [])
    ions = list(ions or [])
    clean_cof_dir = (cofactors_dir or "cofactors_hpc").strip("/ ")
    cof_prefix = f"{clean_cof_dir}/" if clean_cof_dir else ""

    water_gro_map = {
        "tip3p": "spc216.gro",
        "spc": "spc216.gro",
        "spce": "spc216.gro",
        "tip4p": "tip4p.gro",
        "tip4pew": "tip4p.gro",
        "tip5p": "tip5p.gro",
    }
    water_key = str(p.get("water", "tip3p")).strip().lower()
    cs_gro = water_gro_map.get(water_key, "spc216.gro")

    if ligands is None:
        lig_list = [{"resname": "LIG", "mol2": "ligand_pose.mol2", "charge": net_charge}] if has_ligand else []
    else:
        lig_list = [lig for lig in ligands if lig.get("resname")]
        if lig_list and not has_ligand:
            has_ligand = True

    clean_ligs = []
    for lig in lig_list:
        res = re.sub(r"[^A-Za-z0-9]", "", str(lig["resname"]).upper())[:3] or "LIG"
        clean_ligs.append({
            "resname": res,
            "mol2": lig.get("mol2") or f"{res.lower()}_pose.mol2",
            "charge": int(lig.get("charge", net_charge)),
        })

    clean_ions = []
    for ion in ions:
        ion_res = re.sub(r"[^A-Za-z0-9_+-]", "", str(ion.resname).upper()) or "ION"
        if hasattr(ion, "resolved_itp_filename") and callable(ion.resolved_itp_filename):
            ion_itp_name = str(ion.resolved_itp_filename()).strip()
        else:
            ion_itp_name = f"{ion_res}.itp"
        clean_ions.append({
            "resname": ion_res,
            "itp_rel": f"{cof_prefix}{ion_itp_name}",
            "count": int(getattr(ion, "count", 1)),
        })

    n_ligs = len(clean_ligs)
    has_cofactors = bool(organic_cofactors or clean_ions)

    lines = [
        "#!/usr/bin/env bash",
        f"#SBATCH --job-name={job_name}",
        f"#SBATCH --output={job_name}_%j.out",
        f"#SBATCH --error={job_name}_%j.err",
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        "#SBATCH --cpus-per-task=8",
        "#SBATCH --gres=gpu:1",
        "#SBATCH --time=24:00:00",
        "",
        "# Flujo GROMACS generado por BioDock Studio. Es reanudable: omite los pasos cuyo resultado ya existe.",
        "#   En SLURM:  sbatch run_gromacs.sh",
        "#   En local:  bash run_gromacs.sh",
        "",
        'if [ -n "${SLURM_JOB_ID:-}" ]; then',
        "  module load anaconda/anaconda3-26",
        "  module load cuda/cuda-12.2",
        '  eval "$(conda shell.bash hook)"',
        "  conda activate md_env",
        "fi",
        "",
        "set -euo pipefail",
        'GMX="${GMX:-gmx}"',
        'MDRUN_OPTS="${MDRUN_OPTS:--ntomp ${SLURM_CPUS_PER_TASK:-8} -nb auto}"',
        "export GMX_MAXBACKUP=-1",
        "",
    ]

    if p.get("partition"):
        lines.insert(2, f"#SBATCH --partition={p['partition']}")

    # Parametrización de cofactores orgánicos (ya con entorno/módulos cargados)
    if organic_cofactors:
        lines += [
            'COF_CHARGE_METHOD="${COF_CHARGE_METHOD:-' + str(cof_charge_method) + '}"',
            'COF_ATOM_TYPE="${COF_ATOM_TYPE:-' + str(cof_atom_type) + '}"',
            "",
        ]
        for cof in organic_cofactors:
            mol = re.sub(r"[^A-Za-z0-9]", "", str(cof.mol_name).upper()) or "COF"
            pdb_file = str(cof.pdb_filename).strip()
            q_cof = int(cof.net_charge)
            itp_rel = f"{cof_prefix}{mol}.acpype/{mol}_GMX.itp"
            lines += [
                f'if [ ! -f "{itp_rel}" ]; then',
                f'  echo "==> Parametrizando cofactor {mol} desde {cof_prefix}{pdb_file} (carga neta {q_cof:+d})"',
                f'  [ -f "{cof_prefix}{pdb_file}" ] || {{ echo "ERROR: No se encuentra {cof_prefix}{pdb_file}"; exit 1; }}',
                f'  pushd "{clean_cof_dir or "."}" >/dev/null',
                "  if command -v acpype >/dev/null 2>&1; then",
                f'    acpype -i "{pdb_file}" -c "$COF_CHARGE_METHOD" -n {q_cof} -a "$COF_ATOM_TYPE" -o gmx -b "{mol}"',
                "  elif command -v antechamber >/dev/null 2>&1 && command -v parmchk2 >/dev/null 2>&1; then",
                f'    antechamber -i "{pdb_file}" -fi pdb -o "{mol}.mol2" -fo mol2 -c "$COF_CHARGE_METHOD" -nc {q_cof} -at "$COF_ATOM_TYPE"',
                f'    parmchk2 -i "{mol}.mol2" -f mol2 -o "{mol}.frcmod"',
                f'    echo "AVISO: Generados {mol}.mol2 y {mol}.frcmod; conviértelos a GROMACS antes de grompp."',
                "  else",
                '    echo "ERROR: No se encontraron ni acpype ni antechamber/parmchk2." >&2',
                "    popd >/dev/null",
                "    exit 1",
                "  fi",
                "  popd >/dev/null",
                "fi",
                "",
            ]

    # Parametrización de ligandos
    for lig in clean_ligs:
        res = lig["resname"]
        q_net = lig["charge"]
        mol2_file = lig["mol2"]
        lines += [
            f"if [ ! -f {res}_GMX.itp ]; then",
            f'  echo "==> Parametrizando ligando {res} ({p["gaff"]}, cargas {p["charges"]}, carga neta {q_net:+d})"',
            '  command -v acpype >/dev/null || { echo "Falta acpype/AmberTools: conda install -c conda-forge ambertools && pip install acpype"; exit 1; }',
            f'  acpype -i {mol2_file} -b {res} -n {q_net} -a {p["gaff"]} -c {p["charges"]}',
            f"  cp {res}.acpype/{res}_GMX.itp {res}.acpype/{res}_GMX.gro {res}.acpype/posre_{res}.itp .",
            "fi",
            "",
        ]

    n_steps = 7 + (2 * n_ligs) + (1 if has_cofactors else 0)
    s = 1

    lines += [
        f'echo "==> {s}/{n_steps} Topología de la proteína ({p["ff"]} + {p["water"]})"',
        f'[ -f protein.gro ] || $GMX pdb2gmx -f protein_amber.pdb -o protein.gro -p topol.top -i posre.itp -ff {p["ff"]} -water {p["water"]} -ignh',
        "",
    ]

    cur_gro = "protein.gro"

    if has_cofactors:
        s += 1
        next_cof_gro = "with_cofactors.gro"
        ion_checks = [
            f'  [ -f "{ion_info["itp_rel"]}" ] || {{ echo "ERROR: No se encuentra {ion_info["itp_rel"]}"; exit 1; }}'
            for ion_info in clean_ions
        ]
        lines += [
            f'echo "==> {s}/{n_steps} Integrando cofactores/iones en topología y coordenadas"',
            f"if [ ! -f {next_cof_gro} ]; then",
            *ion_checks,
            f'  python3 prepare_system.py add-cofactors {cur_gro} topol.top {next_cof_gro} "{clean_cof_dir}"',
            "fi",
            "",
        ]
        cur_gro = next_cof_gro

    if n_ligs > 0:
        for idx, lig in enumerate(clean_ligs, start=1):
            res = lig["resname"]
            s += 1
            next_gro = "complex.gro" if idx == n_ligs else f"step_lig_{idx}.gro"
            lines += [
                f'echo "==> {s}/{n_steps} Añadiendo ligando {res} ({idx}/{n_ligs})"',
                f"[ -f {next_gro} ] || python3 prepare_system.py merge {cur_gro} {res}_GMX.gro topol.top {res}_GMX.itp {next_gro} {res}",
                "",
            ]
            cur_gro = next_gro

    sys_gro = cur_gro

    s += 1
    lines += [
        f'echo "==> {s}/{n_steps} Caja ({p["box"]}, {p["dist"]:g} nm) y solvatación"',
        f'[ -f newbox.gro ] || $GMX editconf -f {sys_gro} -o newbox.gro -c -d {p["dist"]:g} -bt {p["box"]}',
        f'[ -f solv.gro ] || $GMX solvate -cp newbox.gro -cs {cs_gro} -p topol.top -o solv.gro',
        "",
    ]

    s += 1
    lines += [
        f'echo "==> {s}/{n_steps} Iones: neutralización + {p["conc"]:g} M NaCl"',
        "if [ ! -f solv_ions.gro ]; then",
        "  $GMX grompp -f mdp/ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 2",
        f"  echo SOL | $GMX genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral -conc {p['conc']:g}",
        "fi",
        "",
    ]

    s += 1
    lines += [
        f'echo "==> {s}/{n_steps} Minimización de energía"',
        "[ -f em.gro ] || { $GMX grompp -f mdp/em.mdp -c solv_ions.gro -p topol.top -o em.tpr -maxwarn 2; $GMX mdrun -v -deffnm em $MDRUN_OPTS; }",
        "",
    ]

    s += 1
    extra_groups = [lig["resname"] for lig in clean_ligs] + [
        re.sub(r"[^A-Za-z0-9]", "", str(c.mol_name).upper()) for c in organic_cofactors
    ]
    extra_groups = [g for g in extra_groups if g]
    if extra_groups:
        union_expr = '"Protein" | ' + " | ".join(f'"{g}"' for g in extra_groups)
        excl_expr = '!"Protein" & ' + " & ".join(f'!"{g}"' for g in extra_groups)
        ndx_cmd = (
            "[ -f index.ndx ] || { "
            f"printf '{union_expr}\\n{excl_expr}\\nq\\n' | $GMX make_ndx -f em.tpr -o index.ndx; "
            "}"
        )
    else:
        ndx_cmd = (
            "[ -f index.ndx ] || { "
            "printf '!\"Protein\"\\nq\\n' | $GMX make_ndx -f em.tpr -o index.ndx; "
            "}"
        )

    lines += [
        f'echo "==> {s}/{n_steps} Grupos de índice"',
        ndx_cmd,
        "",
    ]

    s += 1
    lines += [
        f'echo "==> {s}/{n_steps} Equilibración NVT y NPT (con restricciones de posición)"',
        "[ -f nvt.gro ] || { $GMX grompp -f mdp/nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr -maxwarn 2; $GMX mdrun -v -deffnm nvt $MDRUN_OPTS; }",
        "[ -f npt.gro ] || { $GMX grompp -f mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -n index.ndx -o npt.tpr -maxwarn 2; $GMX mdrun -v -deffnm npt $MDRUN_OPTS; }",
        "",
    ]

    s += 1
    lines += [
        f'echo "==> {s}/{n_steps} Producción ({p["prod_ns"]:g} ns)"',
        "[ -f md.gro ] || { $GMX grompp -f mdp/md.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr -maxwarn 2; $GMX mdrun -v -deffnm md $MDRUN_OPTS; }",
        "",
        "# Post-procesado automático para análisis en BioDock Studio (Pestaña 7) y PyMOL",
        'echo "==> Post-procesando trayectoria (PBC, archivos ligeros PyMOL, RMSD, RMSF, Radio de Giro)"',
        "if [ -f md.xtc ] && [ ! -f md_noPBC.xtc ]; then",
        '  printf "Protein\\nSystem\\n" | $GMX trjconv -s md.tpr -f md.xtc -o md_noPBC.xtc -pbc mol -center',
        "fi",
        "if [ -f md_noPBC.xtc ]; then",
        '  [ -f md_dry.pdb ] || printf "non-Water\\n" | $GMX trjconv -s md.tpr -f md_noPBC.xtc -o md_dry.pdb -dump 0',
        '  [ -f md_dry.xtc ] || printf "non-Water\\n" | $GMX trjconv -s md.tpr -f md_noPBC.xtc -o md_dry.xtc',
        '  [ -f rmsd_protein.xvg ] || printf "Backbone\\nBackbone\\n" | $GMX rms -s md.tpr -f md_noPBC.xtc -o rmsd_protein.xvg -tu ns',
        '  [ -f rmsf.xvg ] || printf "C-alpha\\n" | $GMX rmsf -s md.tpr -f md_noPBC.xtc -o rmsf.xvg -res',
        '  [ -f gyrate.xvg ] || printf "Protein\\n" | $GMX gyrate -s md.tpr -f md_noPBC.xtc -o gyrate.xvg',
    ]

    for lig in clean_ligs:
        res = lig["resname"]
        suffix = "" if (n_ligs == 1 and res == "LIG") else f"_{res.lower()}"
        rmsd_out = f"rmsd_ligand{suffix}.xvg"
        hbond_out = f"hbond{suffix}.xvg"
        lines += [
            f'  [ -f {rmsd_out} ] || printf "Backbone\\n{res}\\n" | $GMX rms -s md.tpr -f md_noPBC.xtc -o {rmsd_out} -tu ns',
            f'  if [ ! -f {hbond_out} ]; then',
            '    if $GMX help hbond-legacy >/dev/null 2>&1; then',
            f'      printf "Protein\\n{res}\\n" | $GMX hbond-legacy -s md.tpr -f md_noPBC.xtc -num {hbond_out}',
            '    else',
            f'      printf "Protein\\n{res}\\n" | $GMX hbond -s md.tpr -f md_noPBC.xtc -num {hbond_out}',
            '    fi',
            '  fi',
        ]

    lines += [
        "fi",
        'echo "Hecho. PyMOL: md_dry.pdb + md_dry.xtc  ·  Análisis: *.xvg  ·  Energías: md.edr"',
        "",
    ]

    return "\n".join(lines)


def build_gmx_readme(p, has_ligand, net_charge, changes, n_prot_atoms, lig_resname="LIG"):
    res = "".join(ch for ch in (lig_resname or "LIG").upper() if ch.isalnum())[:3] or "LIG"
    itp_file = f"{res}_GMX.itp"
    gro_file = f"{res}_GMX.gro"
    posre_file = f"posre_{res}.itp"

    lig = (
        f"- **Ligando / cofactor ({res})**: {p['gaff'].upper()} con cargas "
        f"{'AM1-BCC' if p['charges'] == 'bcc' else 'Gasteiger'} (acpype), carga neta {net_charge:+d}.\n"
        if has_ligand
        else "- Sistema sin ligando (apo).\n"
    )
    lig_files = (
        f"- `ligand_pose.mol2` / `.sdf`: ligando/cofactor ({res}) con H en su pose (coordenadas del complejo).\n"
        f"- `{itp_file}`, `{gro_file}`, `{posre_file}`: topología del residuo `{res}` (acpype).\n"
        if has_ligand
        else ""
    )
    ren = ", ".join(f"{v}×{k}" for k, v in sorted(changes.items())) or "ninguno"

    return f"""# Entrada para GROMACS — generada por BioDock Studio

## Contenido
- `protein_amber.pdb`: proteína con H a pH (PDB2PQR/PROPKA); residuos renombrados según su estado de protonación
  (1×ASH, 5×HID, 4×HIE) para que `pdb2gmx` los respete.
- `ligand_pose.mol2` / `.sdf`: ligando/cofactor (LIG) con H en su pose (coordenadas del complejo).
- `LIG_GMX.itp`, `LIG_GMX.gro`, `posre_LIG.itp`: topología del residuo `LIG` (acpype).
- `cofactors_hpc/`: archivos de cofactores orgánicos (p. ej. `PQQ_H.pdb` / `<MOL>.acpype/`) e iones (p. ej. `LI2.itp`), junto con `README_COFACTORES.txt` para el recuento de copias.
- `mdp/`: ions, em, nvt, npt, md.
- `prepare_system.py`: integra cofactores e iones (`add-cofactors`) y une ligandos (`merge`) a la proteína (solo biblioteca estándar de Python).
- `run_gromacs.sh`: todo el flujo, reanudable y configurado para SLURM (incluye parametrización de cofactores/ligandos, montaje del sistema, simulación y post-procesado).

## Modelo
- **Proteína**: amber99sb-ildn · **agua**: tip3p · caja dodecahedron a 1 nm · NaCl 0.15 M (+ neutralización).
- **Cofactores e iones (`cofactors_hpc/`)**: integrados tras `pdb2gmx` (`with_cofactors.gro`) y registrados en `topol.top` según `README_COFACTORES.txt`.
- **Ligando / cofactor (LIG)**: GAFF2 con cargas AM1-BCC (acpype), carga neta +0.
- 300 K, 1 bar, paso 2 fs, restricciones h-bonds (LINCS), PME, cutoffs 1,0 nm.
- Fases: minimización (5000 pasos) → NVT 100 ps → NPT 100 ps (C-rescale) →
  producción 10 ns (Parrinello-Rahman), trayectoria cada 10 ps.

## Cómo usarlo
```bash
# En clúster SLURM (recomendado):
sbatch run_gromacs.sh

# En estación de trabajo local:
bash run_gromacs.sh

Requisitos en el entorno de ejecución: GROMACS ≥ 2021 (C-rescale){", acpype y AmberTools" if has_ligand else ""}.

Antes de producir resultados
Revisa el sistema tras la minimización y las equilibraciones (temperatura, presión, densidad, RMSD), así como la neutralización final considerando la carga formal aportada por cofactores e iones..

Átomos de la proteína en el PDB de entrada: {n_prot_atoms}. Comprueba que no haya huecos de cadena ni residuos no estándar (pdb2gmx avisará).

Las cargas AM1-BCC/GAFF2 son una aproximación estándar para ligandos y cofactores orgánicos; revisa los parámetros no enlazados (sigma/epsilon) y cargas formales de iones o especies metálicas (como LI2) y el comportamiento de cofactores como PQQ o ligandos covalentes antes de dar por buenos los resultados.

Una pose de docking o predicción estructural no es un estado de equilibrio: la minimización y la equilibración con restricciones sirven para relajarla antes de la producción.
"""


def build_gmx_package(p, protein_pdb, ligand=None, lig_files=None, job_name="gmx_md", ligands=None):
    """Devuelve ({ruta: contenido}, resumen). ligand = (mol2, sdf, carga_neta) o None; lig_files = salida de acpype."""
    prot_lines = [l for l in protein_pdb.splitlines() if l.startswith(("ATOM", "HETATM", "TER"))]
    prot_txt, changes = amberize_pdb("\n".join(prot_lines) + "\nEND\n")
    n_atoms = sum(1 for l in prot_lines if l.startswith(("ATOM", "HETATM")))
    has_lig = (ligand is not None) or bool(ligands)
    net = ligand[2] if ligand is not None else 0
    grp = "Protein_LIG" if has_lig else "Protein"
    files = {"protein_amber.pdb": prot_txt, "prepare_system.py": _GMX_HELPERS.strip() + "\n"}
    for name, txt in mdp_files(
        p["temp"], p["pres"], p["dt"], p["em_steps"], p["nvt_ps"], p["npt_ps"],
        p["prod_ns"], p["out_ps"], grp, tc_grp=grp
    ).items():
        files[f"mdp/{name}"] = txt
    if ligand is not None:
        files["ligand_pose.mol2"], files["ligand_pose.sdf"] = ligand[0], ligand[1]
    if lig_files:
        files.update(lig_files)
    files["run_gromacs.sh"] = build_gmx_script(p, has_lig, net, job_name=job_name, ligands=ligands)
    return files, {"changes": changes, "n_prot_atoms": n_atoms, "has_ligand": has_lig, "net": net}


def zip_bytes(files):
    """{ruta: str|bytes} -> ZIP en memoria."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for fname, content in files.items():
            if fname.endswith(".sh"):
                zi = zipfile.ZipInfo(fname)
                zi.external_attr = 0o755 << 16
                z.writestr(zi, content)
            else:
                z.writestr(fname, content)
    return buf.getvalue()


def make_colab_notebook(cells_spec):
    """
    Construye un Jupyter Notebook (.ipynb, nbformat 4.5) válido para Google Colab
    a partir de una lista de tuplas (tipo, codigo_o_markdown), donde tipo es 'code' o 'markdown'.
    """
    cells = []
    for idx, (ctype, text) in enumerate(cells_spec):
        lines = [line + "\n" for line in text.rstrip("\n").splitlines()]
        if lines:
            lines[-1] = lines[-1].rstrip("\n")
        cell = {
            "cell_type": ctype,
            "id": f"biodock_{idx:03d}",
            "metadata": {},
            "source": lines,
        }
        if ctype == "code":
            cell["execution_count"] = None
            cell["outputs"] = []
        cells.append(cell)

    nb = {
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "colab": {
                "provenance": [],
                "gpuType": "T4"
            },
            "kernelspec": {
                "name": "python3",
                "display_name": "Python 3"
            },
            "language_info": {
                "name": "python"
            }
        },
        "cells": cells
    }
    return json.dumps(nb, indent=2, ensure_ascii=False)


def build_boltz_colab_notebook(protein_tag, boltz_yaml):
    """Genera un cuaderno .ipynb autocontenido para ejecutar Boltz-2 en Google Colab con GPU."""
    cells = [
        ("markdown", f"# 🧬 Predicción Biomolecular con Boltz-2 — BioDock Studio\n"
                     f"**Trabajo:** `{protein_tag}`\n\n"
                     f"### Instrucciones rápidas en Google Colab:\n"
                     f"1. Ve al menú **Entorno de ejecución → Cambiar tipo de entorno de ejecución** y selecciona **GPU T4** (o superior).\n"
                     f"2. Pulsa **Entorno de ejecución → Ejecutar todas** (`Ctrl+F9`).\n"
                     f"3. Al finalizar, se descargará `{protein_tag}_boltz_results.zip` listo para auditarlo en la Pestaña 1 (*Auditor de Confianza IA*) de **BioDock Studio**."),
        ("code", "# 1. Verificar GPU asignada en Colab\n"
                 "!nvidia-smi"),
        ("code", "# 2. Instalar Boltz-2 en entorno aislado Python 3.12 con uv (~1 min)\n"
                 "!pip install -q uv\n"
                 "!uv venv /opt/boltz_env --python 3.12 && uv pip install --python /opt/boltz_env/bin/python boltz"),
        ("code", f"# 3. Escribir configuración YAML generada por BioDock Studio\n"
                 f"yaml_content = {boltz_yaml!r}\n\n"
                 f"with open('{protein_tag}.yaml', 'w', encoding='utf-8') as f:\n"
                 f"    f.write(yaml_content)\n\n"
                 f"print('Archivo {protein_tag}.yaml guardado correctamente:')\n"
                 f"print(yaml_content)"),
        ("code", f"# 4. Ejecutar predicción con Boltz-2 (usando servidor MSA remoto)\n"
                 f"!/opt/boltz_env/bin/boltz predict {protein_tag}.yaml \\\n"
                 f"    --accelerator gpu \\\n"
                 f"    --devices 1 \\\n"
                 f"    --use_msa_server \\\n"
                 f"    --out_dir ./out"),
        ("code", f"# 5. Empaquetar y descargar resultados (.cif, confidence_*.json, affinity_*.json)\n"
                 f"import shutil\n"
                 f"from pathlib import Path\n\n"
                 f"zip_base = '{protein_tag}_boltz_results'\n"
                 f"if Path('./out').exists():\n"
                 f"    shutil.make_archive(zip_base, 'zip', './out')\n"
                 f"    print(f'Paquete generado: {{zip_base}}.zip')\n"
                 f"    try:\n"
                 f"        from google.colab import files\n"
                 f"        files.download(f'{{zip_base}}.zip')\n"
                 f"    except ImportError:\n"
                 f"        print('Descarga el archivo desde el panel de archivos de la izquierda.')\n"
                 f"else:\n"
                 f"    print('Error: No se encontró la carpeta ./out. Revisa la salida del paso 4.')")
    ]
    return make_colab_notebook(cells)



# --- EXPORTACIÓN A OPENMM ---

OPENMM_WATERS = {
    "tip3p": "amber14/tip3p.xml",
    "spce": "amber14/spce.xml",
    "tip4pew": "amber14/tip4pew.xml",
}


def build_openmm_script(p, has_ligand):
    """Genera el script en Python para ejecutar la simulación con OpenMM con protocolo análogo a GROMACS
    (Minimización -> NVT con posres -> NPT con posres -> Producción) y post-procesado a .xvg + dry."""
    ff_xml = f"{p['ff']}.xml"
    water_xml = OPENMM_WATERS.get(p["water"], "amber14/tip3p.xml")
    box_shape = "dodecahedron" if p["box"] == "dodecahedron" else "cube"

    if has_ligand:
        lig_imports = (
            "from openff.toolkit import Molecule\n"
            "from openmmforcefields.generators import SystemGenerator\n"
        )
        setup_block = f"""print("==> 1/6 Cargando proteína, ligando y campos de fuerzas ({ff_xml} + OpenFF 2.1.0)...")
pdb = PDBFile('protein_amber.pdb')
off_mol = Molecule.from_file('ligand.sdf', allow_undefined_stereo=True)

system_generator = SystemGenerator(
    forcefields=['{ff_xml}', '{water_xml}'],
    small_molecule_forcefield='openff-2.1.0',
    molecules=[off_mol],
    forcefield_kwargs={{
        'constraints': HBonds,
    }},
    periodic_forcefield_kwargs={{
        'nonbondedMethod': PME,
        'nonbondedCutoff': 1.0 * unit.nanometers,
    }}
)

modeller = Modeller(pdb.topology, pdb.positions)
lig_top = off_mol.to_topology().to_openmm()
lig_pos = off_mol.conformers[0].to_openmm()
# Asegurar nombre de residuo 'LIG' para análisis análogo a GROMACS
for res in lig_top.residues():
    res.name = 'LIG'
modeller.add(lig_top, lig_pos)

print("==> 2/6 Solvatando y añadiendo iones en caja {box_shape} (padding={p['dist']} nm, NaCl={p['conc']} M)...")
modeller.addSolvent(
    system_generator.forcefield,
    model='{p["water"]}',
    boxShape='{box_shape}',
    padding={p['dist']} * unit.nanometer,
    ionicStrength={p['conc']} * unit.molar,
    positiveIon='Na+',
    negativeIon='Cl-'
)
system = system_generator.create_system(modeller.topology, molecules=[off_mol])
"""
    else:
        lig_imports = ""
        setup_block = f"""print("==> 1/6 Cargando estructura y campo de fuerzas ({ff_xml} + {water_xml})...")
forcefield = ForceField('{ff_xml}', '{water_xml}')
pdb = PDBFile('protein_amber.pdb')
modeller = Modeller(pdb.topology, pdb.positions)

print("==> 2/6 Solvatando y añadiendo iones en caja {box_shape} (padding={p['dist']} nm, NaCl={p['conc']} M)...")
modeller.addSolvent(
    forcefield,
    model='{p["water"]}',
    boxShape='{box_shape}',
    padding={p['dist']} * unit.nanometer,
    ionicStrength={p['conc']} * unit.molar,
    positiveIon='Na+',
    negativeIon='Cl-'
)
system = forcefield.createSystem(
    modeller.topology,
    nonbondedMethod=PME,
    nonbondedCutoff=1.0 * unit.nanometers,
    constraints=HBonds
)
"""

    steps_nvt = max(int(round(p['nvt_ps'] / p['dt'])), 1)
    steps_npt = max(int(round(p.get('npt_ps', p['nvt_ps']) / p['dt'])), 1)
    steps_p = max(int(round(p['prod_ns'] * 1000.0 / p['dt'])), 1)
    steps_o = max(int(round(p['out_ps'] / p['dt'])), 1)

    return f"""# -*- coding: utf-8 -*-
\"\"\"
Script de Dinámica Molecular generado por BioDock Studio para OpenMM.
Protocolo equivalente a GROMACS:
  1. Solvatación + neutralización ({p['conc']} M NaCl)
  2. Minimización de energía
  3. Equilibración NVT ({p['nvt_ps']} ps) con restricciones de posición (k = 1000 kJ/mol/nm²)
  4. Equilibración NPT ({p.get('npt_ps', p['nvt_ps'])} ps) con restricciones de posición + Baróstato Monte Carlo
  5. Producción NPT ({p['prod_ns']} ns) libre + post-procesado (.dcd, .xtc sin agua, .xvg)
\"\"\"
import os
import sys
import numpy as np
from openmm import *
from openmm.app import *
from openmm import unit
{lig_imports}
{setup_block}
# Guardar sistema solvatado inicial (equivalente a solv_ions.gro)
with open('solv_ions.pdb', 'w') as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)

# Añadir fuerza de restricciones de posición (equivalente a define = -DPOSRES en GROMACS, k = 1000 kJ/mol/nm²)
posres = CustomExternalForce("0.5 * k * periodicdistance(x, y, z, x0, y0, z0)^2")
posres.addGlobalParameter("k", 1000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
posres.addPerParticleParameter("x0")
posres.addPerParticleParameter("y0")
posres.addPerParticleParameter("z0")

water_resnames = {{'HOH', 'WAT', 'SOL', 'TIP3', 'NA', 'CL', 'Na+', 'Cl-'}}
pos_nm = modeller.positions.value_in_unit(unit.nanometer)
restrained_count = 0
for atom in modeller.topology.atoms():
    if atom.element is not None and atom.element.symbol != 'H' and atom.residue.name not in water_resnames:
        xyz = pos_nm[atom.index]
        posres.addParticle(atom.index, [float(xyz[0]), float(xyz[1]), float(xyz[2])])
        restrained_count += 1
posres_idx = system.addForce(posres)
print(f"    Átomos pesados con restricciones posicionales en equilibración: {{restrained_count}}")

integrator = LangevinMiddleIntegrator(
    {p['temp']} * unit.kelvin,
    1.0 / unit.picosecond,
    {p['dt']} * unit.picoseconds
)

try:
    platform = Platform.getPlatformByName('CUDA')
    properties = {{'Precision': 'mixed'}}
except Exception:
    try:
        platform = Platform.getPlatformByName('OpenCL')
        properties = {{}}
    except Exception:
        platform = Platform.getPlatformByName('CPU')
        properties = {{}}

print("==> Ejecutando en plataforma: " + platform.getName())
simulation = Simulation(modeller.topology, system, integrator, platform, properties)
simulation.context.setPositions(modeller.positions)

print("==> 3/6 Minimización de energía (maxIterations={p['em_steps']})...")
simulation.minimizeEnergy(maxIterations={p['em_steps']})
em_pos = simulation.context.getState(getPositions=True).getPositions()
with open('em.pdb', 'w') as f:
    PDBFile.writeFile(simulation.topology, em_pos, f)

print("==> 4/6 Equilibración NVT con restricciones ({p['nvt_ps']} ps a {p['temp']} K)...")
simulation.context.setVelocitiesToTemperature({p['temp']} * unit.kelvin)
simulation.reporters.append(StateDataReporter(
    'nvt_scalars.csv', 500, step=True, time=True, potentialEnergy=True, temperature=True, speed=True
))
simulation.step({steps_nvt})
simulation.reporters.clear()

print("==> 5/6 Equilibración NPT con restricciones ({p.get('npt_ps', p['nvt_ps'])} ps a {p['pres']} bar)...")
barostat = MonteCarloBarostat({p['pres']} * unit.bar, {p['temp']} * unit.kelvin, 25)
system.addForce(barostat)
simulation.context.reinitialize(preserveState=True)
simulation.reporters.append(StateDataReporter(
    'npt_scalars.csv', 500, step=True, time=True, potentialEnergy=True, temperature=True, density=True, speed=True
))
simulation.step({steps_npt})
simulation.reporters.clear()

# Liberar restricciones de posición para la producción (equivalente a md.mdp sin -DPOSRES)
simulation.context.setParameter("k", 0.0)
system.removeForce(posres_idx)
simulation.context.reinitialize(preserveState=True)

print("==> 6/6 Producción NPT libre ({p['prod_ns']} ns)...")
steps_prod = {steps_p}
steps_out = {steps_o}

simulation.reporters.append(DCDReporter('md.dcd', steps_out, enforcePeriodicBox=True))
simulation.reporters.append(CheckpointReporter('md.chk', steps_out * 10))
simulation.reporters.append(StateDataReporter(
    'md_scalars.csv', steps_out, step=True, time=True, potentialEnergy=True,
    kineticEnergy=True, totalEnergy=True, temperature=True, volume=True, density=True, speed=True
))
simulation.reporters.append(StateDataReporter(
    sys.stdout, max(steps_prod // 20, steps_out), step=True, time=True,
    temperature=True, density=True, speed=True, remainingTime=True, totalSteps=steps_prod
))

simulation.step(steps_prod)
final_pos = simulation.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions()
with open('md_final.pdb', 'w') as f:
    PDBFile.writeFile(simulation.topology, final_pos, f)

# --- Post-procesado automático equivalente a trjconv / rms / rmsf / gyrate / hbond ---
print("==> Post-procesando trayectoria (PBC, md_dry.pdb/.xtc y métricas .xvg para BioDock Studio)...")
try:
    import mdtraj as md

    traj = md.load('md.dcd', top='em.pdb')
    # Centrar moléculas en la caja periódica
    traj.image_molecules(inplace=True)

    # Guardar versión ligera sin agua ni iones para PyMOL (md_dry.pdb + md_dry.xtc)
    dry_idx = traj.topology.select("not water and not (name Na or name Cl or resname NA or resname CL or resname HOH or resname WAT)")
    traj_dry = traj.atom_slice(dry_idx)
    traj_dry[0].save_pdb('md_dry.pdb')
    traj_dry.save_xtc('md_dry.xtc')

    time_ns = np.arange(traj.n_frames) * ({p['out_ps']} / 1000.0)

    def write_xvg(filename, title, xlabel, ylabel, x_vals, y_vals, legend="Serie 1"):
        with open(filename, 'w') as fh:
            fh.write(f'# Generado por BioDock Studio (OpenMM -> MDTraj)\\n')
            fh.write(f'@    title "{{title}}"\\n')
            fh.write(f'@    xaxis  label "{{xlabel}}"\\n')
            fh.write(f'@    yaxis  label "{{ylabel}}"\\n')
            fh.write(f'@    s0 legend "{{legend}}"\\n')
            for xv, yv in zip(x_vals, y_vals):
                fh.write(f"{{xv:12.6f}} {{yv:12.6f}}\\n")

    # 1. RMSD Backbone proteína (nm)
    bb_idx = traj_dry.topology.select("protein and backbone")
    if len(bb_idx) > 0:
        rmsd_prot = md.rmsd(traj_dry, traj_dry, frame=0, atom_indices=bb_idx)
        write_xvg('rmsd_protein.xvg', 'RMSD Backbone (OpenMM)', 'Time (ns)', 'RMSD (nm)', time_ns, rmsd_prot, 'Backbone')

    # 2. RMSF C-alpha por residuo (nm)
    ca_idx = traj_dry.topology.select("protein and name CA")
    if len(ca_idx) > 0:
        traj_aligned = traj_dry.superpose(traj_dry, frame=0, atom_indices=bb_idx if len(bb_idx) > 0 else ca_idx)
        rmsf_vals = md.rmsf(traj_aligned, traj_aligned, frame=0, atom_indices=ca_idx)
        res_nums = [traj_dry.topology.atom(i).residue.resSeq for i in ca_idx]
        write_xvg('rmsf.xvg', 'RMS Fluctuation C-alpha (OpenMM)', 'Residue', 'RMSF (nm)', res_nums, rmsf_vals, 'C-alpha')

    # 3. Radio de giro de la proteína (nm)
    prot_idx = traj_dry.topology.select("protein")
    if len(prot_idx) > 0:
        rg_vals = md.compute_rg(traj_dry.atom_slice(prot_idx))
        write_xvg('gyrate.xvg', 'Radius of Gyration (OpenMM)', 'Time (ns)', 'Rg (nm)', time_ns, rg_vals, 'Protein')

    # 4. RMSD del ligando alineado sobre el backbone y puentes de hidrógeno
    lig_idx = traj_dry.topology.select("resname LIG and not element H")
    if len(lig_idx) > 0 and len(bb_idx) > 0:
        traj_fit = traj_dry.superpose(traj_dry, frame=0, atom_indices=bb_idx)
        ref_xyz = traj_fit.xyz[0, lig_idx, :]
        cur_xyz = traj_fit.xyz[:, lig_idx, :]
        rmsd_lig = np.sqrt(np.mean(np.sum((cur_xyz - ref_xyz) ** 2, axis=2), axis=1))
        write_xvg('rmsd_ligand.xvg', 'RMSD Ligand after Backbone Fit (OpenMM)', 'Time (ns)', 'RMSD (nm)', time_ns, rmsd_lig, 'LIG')

        hbonds = md.baker_hubbard(traj_dry, periodic=False)
        prot_set = set(prot_idx)
        lig_all_set = set(traj_dry.topology.select("resname LIG"))
        hb_counts = []
        for frame_i in range(traj_dry.n_frames):
            # Recalcular puentes H por frame entre proteína y ligando
            fh_hb = md.baker_hubbard(traj_dry[frame_i], periodic=False)
            cnt = sum(
                1 for d, h, a in fh_hb
                if (d in prot_set and a in lig_all_set) or (d in lig_all_set and a in prot_set)
            )
            hb_counts.append(cnt)
        write_xvg('hbond.xvg', 'Hydrogen Bonds Protein-Ligand (OpenMM)', 'Time (ns)', 'Number', time_ns, hb_counts, 'Protein-LIG')

    print("Post-procesado completado: md_dry.pdb, md_dry.xtc y *.xvg generados.")
except ImportError:
    print("AVISO: mdtraj no está instalado en md_env (conda install -c conda-forge mdtraj). "
          "Se omitió la generación automática de md_dry.xtc y *.xvg.")
except Exception as e:
    print(f"AVISO en post-procesado: {{e}}")

print("¡Simulación OpenMM finalizada!")
"""

def build_openmm_slurm(job_name="openmm_md", partition=""):
    """Genera el script SLURM optimizado para nodos GPU usando /scratch."""
    part_line = f"#SBATCH --partition={partition}\n" if partition else ""
    return f"""#!/usr/bin/env bash
#SBATCH --job-name={job_name}
{part_line}#SBATCH --output=openmm_%j.out
#SBATCH --error=openmm_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --time=24:00:00

if [ -n "${{SLURM_JOB_ID:-}}" ]; then
  module purge
  module load anaconda/anaconda3-26
  module load cuda/cuda-12.2
  eval "$(conda shell.bash hook)"
  conda activate md_env
fi

set -euo pipefail
export OPENMM_CPU_THREADS=${{SLURM_CPUS_PER_TASK:-8}}

echo "Host: $(hostname) | Fecha: $(date)"
nvidia-smi || true

# Ejecutar en disco rápido /scratch si existe en el nodo
if [ -n "${{SLURM_JOB_ID:-}}" ] && [ -d "/scratch" ]; then
  export SCRATCH_DIR="/scratch/${{USER}}/${{SLURM_JOB_ID}}"
  mkdir -p "${{SCRATCH_DIR}}"
  cp -p "${{SLURM_SUBMIT_DIR}}"/* "${{SCRATCH_DIR}}/"
  cd "${{SCRATCH_DIR}}"

  trap 'cp -av "${{SCRATCH_DIR}}"/* "${{SLURM_SUBMIT_DIR}}/" 2>/dev/null || true; cd "${{SLURM_SUBMIT_DIR}}"; rm -rf "${{SCRATCH_DIR}}"' EXIT
fi

python3 -u run_openmm.py
"""


def build_openmm_colab_notebook(job_name="openmm_md", has_ligand=False):
    """Genera un cuaderno .ipynb listo para ejecutar el paquete OpenMM en Google Colab con GPU."""
    pkg_list = (
        "python=3.11 'openmm<8.3' 'cuda-version=12.4' openmmforcefields openff-toolkit ambertools mdtraj importlib_resources"
        if has_ligand
        else "python=3.11 'openmm<8.3' 'cuda-version=12.4' mdtraj"
    )
    cells = [
        ("markdown", f"# ⚡ Dinámica Molecular con OpenMM — BioDock Studio\n"
                     f"**Simulación:** `{job_name}`\n\n"
                     f"### Cómo ejecutar este cuaderno en Google Colab:\n"
                     f"1. Activa la aceleración por hardware: **Entorno de ejecución → Cambiar tipo de entorno de ejecución → GPU T4**.\n"
                     f"2. Ejecuta las celdas en orden (**1 → 2 → 3 → 4**). No es necesario reiniciar el kernel.\n"
                     f"   * *Nota:* Si ya subiste el archivo `.zip` al panel de archivos de Colab, la Celda 2 lo descomprimirá automáticamente; si no, te pedirá subirlo."),
        ("code", f"# 1. Instalar Micromamba + entorno aislado Python 3.11 con OpenMM (CUDA) y MDTraj\n"
                 f"!curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj -C /usr/local/bin --strip-components=1 bin/micromamba\n"
                 f"!micromamba create -y -n md_env -c conda-forge {pkg_list}\n"
                 f"!nvidia-smi"),
        ("code", "# 2. Comprobar archivos del paquete (descomprimir .zip existente o pedir subida)\n"
                 "import glob, os, zipfile\n\n"
                 "if not os.path.exists('run_openmm.py'):\n"
                 "    existing_zips = [z for z in sorted(glob.glob('*.zip')) if not z.endswith('_resultados_md.zip')]\n"
                 "    if existing_zips:\n"
                 "        for fname in existing_zips:\n"
                 "            with zipfile.ZipFile(fname, 'r') as zf:\n"
                 "                zf.extractall('.')\n"
                 "            print(f'Extraído automáticamente: {fname}')\n"
                 "    if not os.path.exists('run_openmm.py'):\n"
                 "        from google.colab import files\n"
                 "        print('Sube el archivo .zip descargado desde la pestaña OpenMM de BioDock Studio:')\n"
                 "        uploaded = files.upload()\n"
                 "        for fname in uploaded:\n"
                 "            if fname.endswith('.zip'):\n"
                 "                with zipfile.ZipFile(fname, 'r') as zf:\n"
                 "                    zf.extractall('.')\n"
                 "                print(f'Extraído: {fname}')\n"
                 "else:\n"
                 "    print('Archivos de entrada detectados en el directorio actual.')"),
        ("code", "# 3. Ejecutar simulación de Dinámica Molecular y post-procesado (.xvg + dry)\n"
                 "!MPLBACKEND=Agg micromamba run -n md_env python -u run_openmm.py"),
        ("code", f"# 4. Empaquetar y descargar trayectorias ligeras y métricas .xvg\n"
                 f"import glob, zipfile\n\n"
                 f"out_zip = '{job_name}_resultados_md.zip'\n"
                 f"patterns = ['*.xvg', 'md_dry.pdb', 'md_dry.xtc', 'md_final.pdb', '*_scalars.csv']\n"
                 f"to_pack = []\n"
                 f"for pat in patterns:\n"
                 f"    to_pack.extend(glob.glob(pat))\n\n"
                 f"with zipfile.ZipFile(out_zip, 'w', zipfile.ZIP_DEFLATED) as zf:\n"
                 f"    for f in sorted(set(to_pack)):\n"
                 f"        zf.write(f)\n"
                 f"        print('Añadido:', f)\n\n"
                 f"try:\n"
                 f"    from google.colab import files\n"
                 f"    files.download(out_zip)\n"
                 f"except ImportError:\n"
                 f"    print(f'Resultados guardados en {{out_zip}}')")
    ]
    return make_colab_notebook(cells)


def build_openmm_package(p, protein_pdb, ligand_sdf=None, job_name="openmm_md"):
    """Crea el diccionario de archivos para el paquete descargable de OpenMM."""
    prot_lines = [l for l in protein_pdb.splitlines() if l.startswith(("ATOM", "HETATM", "TER"))]
    prot_txt, _ = amberize_pdb("\n".join(prot_lines) + "\nEND\n")
    has_ligand = bool(ligand_sdf and ligand_sdf.strip())

    lig_req = (
        "\n- `ligand.sdf`: Coordenadas 3D y topología química del ligando (con hidrógenos).\n"
        "- Paquetes adicionales para ligando: `conda install -c conda-forge openmmforcefields openff-toolkit`\n"
        if has_ligand else ""
    )

    readme_text = f"""# Entrada para OpenMM — Generado por BioDock Studio

## Contenido
- `protein_amber.pdb`: Estructura proteica preparada.
- `run_openmm.py`: Script de ejecución en Python.
- `run_openmm.sh`: Script de envío a cola SLURM (GPU).{lig_req}

## Ejecución
```bash
# En clúster SLURM:
sbatch run_openmm.sh

# En estación de trabajo local:
python3 run_openmm.py
```

Requisitos: OpenMM (conda install -c conda-forge openmm openmmforcefields openff-toolkit ambertools mdtraj)
"""

    files = {
        "protein_amber.pdb": prot_txt,
        "run_openmm.py": build_openmm_script(p, has_ligand),
        "run_openmm.sh": build_openmm_slurm(job_name=job_name, partition=p.get("partition", "")),
        f"{job_name}_Colab.ipynb": build_openmm_colab_notebook(job_name=job_name, has_ligand=has_ligand),
        "README.md": readme_text,
    }
    if has_ligand:
        files["ligand.sdf"] = ligand_sdf
    return files


# --- ANÁLISIS DE TRAYECTORIAS GROMACS / OpenMM (.xvg) ---

def parse_xvg(text):
    """Lee un archivo .xvg de GROMACS/Grace y extrae metadatos, leyendas y columnas numéricas."""
    import numpy as np
    title = "Trayectoria GROMACS"
    xlabel = "Tiempo / Residuo"
    ylabel = "Valor"
    legends = {}
    rows = []

    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if s.startswith("@"):
            m_title = re.search(r'@\s+title\s+"([^"]*)"', s)
            if m_title:
                title = m_title.group(1)
                continue
            m_xlab = re.search(r'@\s+xaxis\s+label\s+"([^"]*)"', s)
            if m_xlab:
                xlabel = m_xlab.group(1)
                continue
            m_ylab = re.search(r'@\s+yaxis\s+label\s+"([^"]*)"', s)
            if m_ylab:
                ylabel = m_ylab.group(1)
                continue
            m_leg = re.search(r'@\s+s(\d+)\s+legend\s+"([^"]*)"', s)
            if m_leg:
                legends[int(m_leg.group(1))] = m_leg.group(2)
                continue
            continue
        parts = s.split()
        try:
            rows.append([float(v) for v in parts])
        except ValueError:
            continue

    if not rows:
        raise ValueError("El archivo .xvg no contiene datos numéricos válidos.")

    arr = np.array(rows, dtype=float)
    n_series = arr.shape[1] - 1
    series_names = [legends.get(i, f"Serie {i + 1}") for i in range(n_series)]
    return {
        "title": title,
        "xlabel": xlabel,
        "ylabel": ylabel,
        "x": arr[:, 0],
        "y": arr[:, 1:],
        "series": series_names,
    }


def render_xvg_figure(parsed, x_min, x_max, dark=True, show_window=True, smooth_win=1):
    """Genera una figura Matplotlib lista para publicación a partir de datos .xvg."""
    import numpy as np
    import matplotlib.pyplot as plt

    bg = "#0a0c10" if dark else "#ffffff"
    fg = "#e8eaed" if dark else "#111111"
    grid_col = "#1e2430" if dark else "#e5e7eb"
    palette = ["#19e3c5", "#4d7cff", "#ff4fd8", "#ff9f43", "#ffd166", "#ff4b5c", "#a78bfa"]

    fig, ax = plt.subplots(figsize=(9, 4.4), dpi=160)
    fig.patch.set_facecolor(bg)
    ax.set_facecolor(bg)

    x = parsed["x"]
    y_mat = parsed["y"]
    mask = (x >= x_min) & (x <= x_max)

    if show_window and np.any(mask):
        ax.axvspan(x_min, x_max, color="#19e3c5" if dark else "#0d9488", alpha=0.10,
                   label="Ventana estacionaria")

    for idx, sname in enumerate(parsed["series"]):
        col = palette[idx % len(palette)]
        y_col = y_mat[:, idx]
        if smooth_win > 1 and len(y_col) >= smooth_win:
            ax.plot(x, y_col, color=col, alpha=0.22, linewidth=0.8)
            kernel = np.ones(smooth_win) / smooth_win
            y_plot = np.convolve(y_col, kernel, mode="same")
            lbl = f"{sname} (media móvil {smooth_win})"
        else:
            y_plot = y_col
            lbl = sname

        if np.any(mask):
            mean_val = float(np.mean(y_col[mask]))
            std_val = float(np.std(y_col[mask]))
            lbl = f"{lbl} [{mean_val:.3f} ± {std_val:.3f}]"

        ax.plot(x, y_plot, color=col, linewidth=1.6, label=lbl)

    ax.set_title(parsed["title"], color=fg, fontsize=12, fontweight="bold", pad=10)
    ax.set_xlabel(parsed["xlabel"], color=fg, fontsize=10)
    ax.set_ylabel(parsed["ylabel"], color=fg, fontsize=10)
    ax.tick_params(colors=fg, labelsize=9)
    for spine in ax.spines.values():
        spine.set_color(grid_col)
    ax.grid(True, linestyle="--", linewidth=0.6, color=grid_col, alpha=0.8)
    leg = ax.legend(frameon=True, facecolor=bg, edgecolor=grid_col, fontsize=8.5, loc="best")
    for text in leg.get_texts():
        text.set_color(fg)
    fig.tight_layout()
    return fig

# ==============================================================================
# 2. ESTILOS CSS Y DICCIONARIOS GLOBALES
# ==============================================================================
st.markdown(
    """
<style>
:root { --bg:#000000; --panel:#0a0c10; --border:#1e2430; --accent:#19e3c5;
        --accent2:#4d7cff; --text:#e8eaed; --muted:#c0c7d0; }

html, body, .stApp, [data-testid="stAppViewContainer"], [data-testid="stHeader"],
[data-testid="stToolbar"], [data-testid="stSidebar"] { background-color: var(--bg) !important; color: var(--text); }

.block-container { padding-top: 2rem; max-width: 1500px; }

h1 { background: linear-gradient(90deg, #19e3c5, #4d7cff, #b06bff);
     -webkit-background-clip: text; -webkit-text-fill-color: transparent; font-weight: 800; }
h2, h3, h4, h5 { color: #ffffff !important; }
p, li, label, span, .stMarkdown, [data-testid="stCaptionContainer"] { color: var(--text); }
[data-testid="stCaptionContainer"] * { color: var(--muted) !important; }
hr { border-color: var(--border) !important; }

/* Contenedores con borde */
[data-testid="stVerticalBlockBorderWrapper"] { border-color: var(--border) !important; border-radius: 14px; }

/* Métricas */
[data-testid="stMetric"] { background: var(--panel); border: 1px solid var(--border);
                           border-radius: 12px; padding: 12px 16px; }
[data-testid="stMetricLabel"] * { color: var(--muted) !important; }
[data-testid="stMetricValue"] { color: var(--accent) !important; }

/* Botones */
.stButton > button, .stDownloadButton > button {
    border-radius: 10px !important; 
    border: 1px solid #3a445d !important; 
    background: #0f131b !important; 
    color: var(--text) !important; 
}

.stButton > button:hover, .stDownloadButton > button:hover {
    border-color: var(--accent) !important; 
    color: var(--accent) !important; 
}

/* Desplegables flotantes */
div[data-baseweb="popover"] ul, div[data-baseweb="popover"] > div { 
    background-color: var(--panel) !important; 
    border: 1px solid #3a445d !important;
}

span[data-baseweb="tag"] { 
    background-color: #0f2f36 !important; 
    color: var(--accent) !important; 
}

/* Inputs */
div[data-baseweb="select"] > div, 
div[data-baseweb="input"] > div, 
textarea,
[data-testid="stFileUploaderDropzone"] { 
    background-color: var(--panel) !important;
    border: 1px solid #3a445d !important; 
    color: #ffffff !important; 
}

input, textarea, div[data-baseweb="select"] span {
    color: #ffffff !important;
}

input::placeholder, textarea::placeholder {
    color: #9ca3af !important; 
}

/* Pestañas */
button[data-baseweb="tab"] { color: var(--muted); background: transparent; }
button[data-baseweb="tab"][aria-selected="true"] { color: var(--accent); }
div[data-baseweb="tab-highlight"] { background-color: var(--accent) !important; }
div[data-baseweb="tab-border"] { background-color: var(--border) !important; }

/* Código / secuencia */
[data-testid="stCode"] pre, [data-testid="stCode"] code { background: var(--panel) !important; color: #b8f5e8 !important; }
[data-testid="stAlert"] { background: var(--panel); border: 1px solid var(--border); }
</style>
""",
    unsafe_allow_html=True,
)

AA_3TO1 = {
    'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
    'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
    'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y',
    'MSE': 'M',
}
WATER_NAMES = {"HOH", "WAT", "DOD", "H2O"}
COMMON_IONS = {"NA", "CL", "K", "MG", "ZN", "CA", "FE", "CU", "MN", "SO4", "PO4", "EDTA"}


BIODOCK_USER_GUIDE_MD = """# 📘 Guía Rápida de Usuario — BioDock Studio

**BioDock Studio** es una plataforma integral para inspeccionar estructuras biomoleculares, preparar cálculos de predicción con IA, docking molecular y dinámica molecular, y analizar sus resultados (tanto en PC local / Google Colab como en clústeres HPC con SLURM).

---

## 🗺️ Mapa de las 7 pestañas

### 1. 👁️ Visor 3D & Preparación
* **Carga de estructuras:**
  * **Código PDB (RCSB):** Descarga directa por código de 4 caracteres (ej. `1HSG`).
  * **Archivo local (`.pdb` / `.cif`):** Carga estructuras propias o modelos generados por IA.
  * **Secuencia de aminoácidos (HPC / Colab):** Genera archivos `.yaml` multi-entidad (proteínas + ligandos SMILES), `.fasta`, scripts SLURM y cuadernos de Google Colab para **Boltz-2**, **AlphaFold2** y **Rosetta**.
  * **Auditor de Confianza IA:** Evalúa modelos de **Boltz-2 / AlphaFold 3** (`.cif`/`.pdb` + `confidence_*.json` + `affinity_*.json`), mostrando `pTM`, `ipTM`, `pLDDT`, $\Delta G$ e $\text{IC}_{50}$ estimada, y permite cargar el modelo como estructura activa.
* **Limpieza y filtrado:** Selección de cadenas, eliminación de aguas (`HOH`) e iones, y retención selectiva de cofactores esenciales (ej. `NAP`, `HEM`, `ZN`) para mantenerlos fijos en el receptor.
* **Visor 3D e interacciones:** Representaciones *Cartoon*, superficie, bolsillo de unión, detección de interacciones con **PLIP** (puentes de H, hidrofóbicos, $\pi$-stacking, puentes salinos...), mapa 2D y exportación a **PNG**, **ChimeraX (`.cxc`)** y **PyMOL (`.pse`/`.pml`)**.

### 2. 📊 Propiedades Fisicoquímicas & Secuencia
* **Metadatos RCSB:** Método experimental, resolución, organismo, sistema de expresión y detección automática de proteínas de membrana.
* **Análisis de secuencia:** Peso molecular, punto isoeléctrico ($pI$), índice de inestabilidad, aromaticidad, porcentaje de hélice $\alpha$ / lámina $\beta$ y exportación a **FASTA**.

### 3. 🧪 Preparación Docking (Vina)
* **Preparación del ligando:** Protonación a pH fisiológico, asignación de órdenes de enlace desde SMILES, conformación 3D (ETKDG/MMFF94) y exportación a `.sdf` y `.pdbqt` (Meeko / Open Babel). Soporta ligandos cristalográficos, archivos múltiples (`.sdf`, `.mol2`, `.smi`) o SMILES pegados.
* **Preparación del receptor:** Protonación avanzada con **PDB2PQR + PROPKA** (o rápida con Open Babel) y generación del receptor rígido `.pdbqt` incluyendo cofactores conservados.
* **Caja de docking (*Grid Box*) y exportación:** Ajuste visual interactivo de centro y dimensiones, cálculo de volumen y descarga de paquetes `.zip` listos para correr en **PC local** (`run_vina.py`) o **clúster HPC** (`SLURM` / *Job Array*), tanto en modo **docking global** como **re-puntuación / minimización local** (`--score_only` + `--local_only`).

### 4. 📈 Resultados de Docking
* Lectura de poses de salida (`.pdbqt`, `.sdf`, `.pdb`), tabla de energías ($\Delta G$ en kcal/mol) y constante de inhibición estimada ($K_i$).
* Cálculo de **RMSD** frente al ligando cristalográfico (validación de *redocking*, criterio $\le 2.0\text{ \AA}$).
* Inspección 3D y mapa 2D de interacciones pose a pose, matriz comparativa residuos $\times$ poses y exportación a PNG, ChimeraX o PyMOL.

### 5. 🧬 GROMACS (Dinámica Molecular)
* Genera un paquete completo y reanudable (`run_gromacs.sh`) con nomenclatura AMBER (`HID`/`HIE`/`HIP`/`ASH`/`GLH`/`CYX`), parametrización de ligando (`acpype` + GAFF2/AM1-BCC), archivos `.mdp` (minimización, NVT, NPT y producción) y post-procesado automático a `md_dry.pdb`, `md_dry.xtc` y métricas `.xvg`.

### 6. ⚡ OpenMM (Dinámica Molecular en GPU)
* Genera un paquete Python (`run_openmm.py`) equivalente al protocolo de GROMACS usando campos de fuerza AMBER + **OpenFF 2.1.0** para el ligando, preparado para ejecutar en **GPU local**, **SLURM** o **Google Colab** (`.ipynb`), generando al final los mismos archivos `.xvg` y trayectorias sin agua.

### 7. 📉 Análisis DM (`.xvg`)
* Sube los archivos `.xvg` generados por GROMACS u OpenMM (`rmsd_protein.xvg`, `rmsd_ligand.xvg`, `rmsf.xvg`, `gyrate.xvg`, `hbond.xvg`...).
* Calcula automáticamente medias y desviaciones estándar en la fase estacionaria, exporta el resumen estadístico a `.csv` y genera gráficas listas para publicación en **PNG (300 DPI)** y **SVG vectorial**.

---

## 🔄 Flujos de trabajo recomendados

1. **Predicción con IA → Validación física:**
   * Pestaña 1 (Secuencias → Boltz-2) → Auditor de Confianza IA → Cargar modelo activo → Pestaña 3 (Re-puntuación local Vina) o Pestaña 5/6 (Dinámica Molecular).
2. **Docking clásico y Cribado Virtual:**
   * Pestaña 1 (Cargar PDB y limpiar) → Pestaña 3 (Preparar receptor, ligandos y caja → descargar `.zip`) → Ejecutar Vina → Pestaña 4 (Analizar poses y RMSD).
3. **Dinámica Molecular y Análisis:**
   * Pestaña 3 (Preparar receptor con PDB2PQR/PROPKA) → Pestaña 5 (GROMACS) o Pestaña 6 (OpenMM) → Ejecutar simulación → Pestaña 7 (Subir `.xvg` y exportar figuras).
"""


def guide_md_to_html(md_text):
    """Convierte Markdown básico (#, ##, ###, **, *, listas, ---, `code`) a HTML limpio sin dependencias."""
    import html as _h

    def _inline(txt):
        # 1. Convertir restos de LaTeX simple ($...$) a Unicode limpio
        txt = txt.replace("\r", "\\r")
        txt = re.sub(r"\$([^$]+)\$", lambda m: (
            m.group(1)
            .replace(r"\rightarrow", "→")
            .replace(r"\Delta", "Δ")
            .replace(r"\le", "≤")
            .replace(r"\ge", "≥")
            .replace(r"\times", "×")
            .replace(r"\alpha", "α")
            .replace(r"\beta", "β")
            .replace(r"\pi", "π")
            .replace(r"\AA", "Å")
            .replace(r"\text{", "").replace("}", "")
        ), txt)
        # 2. Escapar HTML y transformar formato en línea de Markdown
        txt = _h.escape(txt)
        txt = re.sub(r"`([^`]+)`", r"<code>\1</code>", txt)
        txt = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", txt)
        txt = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<em>\1</em>", txt)
        return txt

    out = []
    list_stack = []  # pila de niveles de indentación para listas anidadas

    def _close_lists(target_indent=-1):
        while list_stack and list_stack[-1] >= target_indent:
            list_stack.pop()
            out.append("</ul>")

    for raw in md_text.splitlines():
        s = raw.strip()
        if not s:
            _close_lists(0)
            continue
        if s == "---":
            _close_lists(0)
            out.append("<hr>")
            continue
        if s.startswith("### "):
            _close_lists(0)
            out.append(f"<h3>{_inline(s[4:])}</h3>")
            continue
        if s.startswith("## "):
            _close_lists(0)
            out.append(f"<h2>{_inline(s[3:])}</h2>")
            continue
        if s.startswith("# "):
            _close_lists(0)
            out.append(f"<h1>{_inline(s[2:])}</h1>")
            continue

        m_li = re.match(r"^(\s*)[*-]\s+(.*)$", raw)
        if m_li:
            indent = len(m_li.group(1))
            if not list_stack or indent > list_stack[-1]:
                list_stack.append(indent)
                out.append("<ul>")
            elif indent < list_stack[-1]:
                _close_lists(indent + 1)
                if not list_stack:
                    list_stack.append(indent)
                    out.append("<ul>")
            out.append(f"<li>{_inline(m_li.group(2))}</li>")
            continue

        m_ol = re.match(r"^(\s*)\d+\.\s+(.*)$", raw)
        if m_ol:
            _close_lists(0)
            out.append(f"<p style='margin-left:1rem;'><strong>•</strong> {_inline(m_ol.group(2))}</p>")
            continue

        _close_lists(0)
        out.append(f"<p>{_inline(s)}</p>")

    _close_lists(0)
    body = "\n".join(out)

    return f"""<!DOCTYPE html>
<html lang="es">
<head>
<meta charset="utf-8">
<title>Guía Rápida — BioDock Studio</title>
<style>
  body {{ font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif; max-width: 880px;
         margin: 2.5rem auto; padding: 0 1.5rem; line-height: 1.65; color: #1f2937; background: #ffffff; }}
  h1 {{ color: #0f172a; border-bottom: 2px solid #14b8a6; padding-bottom: 0.4rem; }}
  h2 {{ color: #0f766e; margin-top: 2rem; }}
  h3 {{ color: #1e3a8a; margin-top: 1.4rem; }}
  code {{ background: #f1f5f9; color: #0f172a; padding: 0.15rem 0.4rem; border-radius: 4px;
          font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 0.9em; }}
  ul {{ padding-left: 1.4rem; margin: 0.4rem 0; }}
  li {{ margin: 0.3rem 0; }}
  hr {{ border: none; border-top: 1px solid #e2e8f0; margin: 1.8rem 0; }}
</style>
</head>
<body>
{body}
</body>
</html>"""


# ==============================================================================
# 3. PREPARACIÓN DE VARIABLES Y RENDERIZADO DE PESTAÑAS (TABS)
# ==============================================================================

# CABECERA GLOBAL (Título + Botón de Ayuda + Estructura activa)

col_title, col_help = st.columns([4.5, 1], vertical_alignment="center")
with col_title:
    st.title("🧬 BioDock Studio")
with col_help:
    st.download_button(
        label="📘 Guía de ayuda (.html)",
        data=guide_md_to_html(BIODOCK_USER_GUIDE_MD).encode("utf-8"),
        file_name="BioDock_Studio_Guia_Usuario.html",
        mime="text/html",
        width="stretch",
        help="Descarga una guía rápida con las funciones y flujos de trabajo de las 7 pestañas.",
    )

has_pdb = bool(st.session_state.get("raw_pdb"))
raw_pdb = st.session_state.get("raw_pdb", "")
pdb_name = st.session_state.get("pdb_name", "sistema")
mol_title = st.session_state.get("molecule_title") or extract_molecule_name(raw_pdb, default_code=pdb_name)
result = None
lig_options = []
retained_tuple = ()

if has_pdb:
    title_suffix = f" — *{mol_title}*" if mol_title and mol_title.upper() != pdb_name.upper() else ""
    st.caption(f"📌 **Estructura activa:** `{pdb_name}`{title_suffix}")
    chain_summary = get_chain_summary(raw_pdb)
    all_chains = list(chain_summary.keys())
else:
    st.caption("📌 **Estructura activa:** *Ninguna cargada (puedes cargar una en la primera pestaña o subir archivos directamente en Análisis / MD)*")

tab1, tab2, tab3, tab4, tab5, tab6, tab7 = st.tabs([
    "👁️ Visor 3D & Preparación", 
    "📊 Propiedades Fisicoquímicas & Secuencia",
    "🧪 Preparación Docking (Vina)", 
    "📈 Resultados de Docking", 
    "🧬 GROMACS", 
    "⚡ OpenMM",
    "📉 Análisis DM (.xvg)"
])


CONVENTIONAL_LIGANDS = ["PQQ", "FAD", "FMN", "NAD", "NAP", "HEM", "ATP", "ADP", "GTP", "PLP"]

def render_unconventional_ligand_dialog(
    detected_raw_resnames: list[str],
    default_map: dict[str, str],
    key_prefix: str = "unconv_lig",
) -> dict[str, str]:
    """
    Muestra alerta para residuos >3 caracteres (ej. LIG1) y permite elegir
    un ligando convencional o introducir uno propio de hasta 3 letras.
    Devuelve explicit_map actualizado.
    """
    overrides = dict(st.session_state.get(f"{key_prefix}_overrides", {}))
    changes_log = []

    for raw_name in detected_raw_resnames:
        r_up = raw_name.strip().upper()
        suggested = default_map.get(r_up, r_up[:3])
        current_val = overrides.get(r_up, suggested)

        st.warning(
            f"⚠️ **Ligando no convencional detectado:** `{r_up}` "
            f"(nombre normalizado por defecto: `{suggested}`)."
        )

        c_sel, c_txt = st.columns([1.4, 1])
        options = ["Por defecto (normalizado)"] + CONVENTIONAL_LIGANDS + ["Escribir otro..."]
        default_idx = options.index(current_val) if current_val in CONVENTIONAL_LIGANDS else 0

        with c_sel:
            choice = st.selectbox(
                f"Asignar nombre convencional a `{r_up}`:",
                options,
                index=default_idx,
                key=f"{key_prefix}_sel_{r_up}",
            )

        chosen_code = suggested
        if choice == "Escribir otro...":
            with c_txt:
                typed = st.text_input(
                    "Código (máx. 3 letras):",
                    value=current_val if current_val not in CONVENTIONAL_LIGANDS else "",
                    max_chars=3,
                    key=f"{key_prefix}_txt_{r_up}",
                    help="El estándar PDB admite como máximo 3 caracteres en el nombre del residuo.",
                ).strip().upper()
            if len(raw_name.strip()) > 0 and choice == "Escribir otro...":
                st.caption("ℹ️ Introduce un código de **1 a 3 caracteres** (ej. `PQQ`).")
            clean_typed = "".join(ch for ch in typed if ch.isalnum())[:3]
            if typed and clean_typed != typed:
                st.caption("⚠️ Se han eliminado caracteres no alfanuméricos o excedentes (>3).")
            chosen_code = clean_typed if clean_typed else suggested
        elif choice != "Por defecto (normalizado)":
            chosen_code = choice

        overrides[r_up] = chosen_code
        if chosen_code != suggested:
            changes_log.append(f"`{r_up}` → `{chosen_code}` (sugerido `{suggested}`)")
        else:
            changes_log.append(f"`{r_up}` → `{chosen_code}` (por defecto)")

    st.session_state[f"{key_prefix}_overrides"] = overrides
    if changes_log:
        st.info("📝 **Mapeo activo de ligandos:** " + " | ".join(changes_log))

    return overrides


from dataclasses import dataclass


@dataclass
class OrganicCofactorSpec:
    mol_name: str          # Ej.: "PQQ", "FAD", "HEM", "LG1"
    pdb_filename: str      # Ej.: "PQQ_H.pdb"
    net_charge: int = 0    # Carga formal neta al pH de trabajo
    count: int = 1         # Número de copias en el sistema


@dataclass
class IonCofactorSpec:
    resname: str           # Ej.: "LI2", "ZN2", "MG2"
    atom_name: str         # Ej.: "LA", "ZN", "MG"
    atomic_number: int     # Ej.: 57, 30, 12
    mass: float            # Masa atómica (u)
    charge: float          # Carga formal (p. ej. 3.0, 2.0)
    sigma_nm: float        # Parámetro LJ sigma (nm)
    epsilon_kj_mol: float  # Parámetro LJ epsilon (kJ/mol)
    count: int = 1         # Número de iones en el sistema
    atomtype: str | None = None
    itp_filename: str | None = None

    def resolved_atomtype(self) -> str:
        if self.atomtype:
            return self.atomtype.strip()
        return f"{self.resname.strip().lower()}_ion"

    def resolved_itp_filename(self) -> str:
        if self.itp_filename:
            return self.itp_filename.strip()
        return f"{self.resname.strip().upper()}.itp"


def build_ion_itp(ion: IonCofactorSpec) -> str:
    """Genera un archivo .itp genérico para cualquier ion monoatómico no tabulado."""
    res = ion.resname.strip().upper()[:4]
    at_name = ion.atom_name.strip()[:4]
    at_type = ion.resolved_atomtype()

    return (
        f"; Topología genérica generada por BioDock para el ion {res} (carga {ion.charge:+.1f})\n"
        f"; Verifica los parámetros no enlazados (sigma/epsilon) según el campo de fuerza y modelo de ion\n\n"
        f"[ atomtypes ]\n"
        f"; name      at.num   mass      charge ptype  sigma      epsilon\n"
        f"{at_type:<10s} {ion.atomic_number:6d} {ion.mass:10.4f} {ion.charge:8.3f}   A"
        f"     {ion.sigma_nm:10.6f} {ion.epsilon_kj_mol:10.6f}\n\n"
        f"[ moleculetype ]\n"
        f"; Name            nrexcl\n"
        f"{res:<16s} 1\n\n"
        f"[ atoms ]\n"
        f";   nr  type        resnr residue  atom   cgnr     charge       mass\n"
        f"     1  {at_type:<10s}     1  {res:<6s} {at_name:<5s}     1"
        f" {ion.charge:10.4f} {ion.mass:10.4f}\n"
    )


def build_hpc_cofactors_script(
    organic_cofactors: list[OrganicCofactorSpec],
    ions: list[IonCofactorSpec] | None = None,
    charge_method: str = "bcc",
    atom_type: str = "gaff2",
    hpc_setup_cmd: str = "# Carga aquí tus módulos o entorno conda de GROMACS / ACPYPE / AmberTools",
    cofactors_dir: str = "cofactors_hpc",
) -> str:
    """Genera un script shell genérico para parametrizar múltiples cofactores/ligandos en el superordenador."""
    ions = ions or []
    clean_dir = cofactors_dir.strip("/ ")

    cofactor_blocks = []
    for cof in organic_cofactors:
        mol = cof.mol_name.strip().upper()
        pdb_file = cof.pdb_filename
        block = f"""
echo "--- Procesando cofactor/ligando: {mol} (archivo: {pdb_file}, carga: {cof.net_charge}) ---"
if [[ ! -f "{pdb_file}" ]]; then
  echo "ERROR: No se encuentra {pdb_file} en el directorio actual ($PWD)." >&2
  exit 1
fi

if command -v acpype >/dev/null 2>&1; then
  acpype -i "{pdb_file}" -c "$CHARGE_METHOD" -n {cof.net_charge} -a "$ATOM_TYPE" -o gmx -b "{mol}"
  echo "Generado {mol}.acpype/ para {mol}."
elif command -v antechamber >/dev/null 2>&1 && command -v parmchk2 >/dev/null 2>&1; then
  antechamber -i "{pdb_file}" -fi pdb -o "{mol}.mol2" -fo mol2 -c "$CHARGE_METHOD" -nc {cof.net_charge} -at "$ATOM_TYPE"
  parmchk2 -i "{mol}.mol2" -f mol2 -o "{mol}.frcmod"
  echo "Generados {mol}.mol2 y {mol}.frcmod; conviértelos a GROMACS con ACPYPE o ParmEd."
else
  echo "ERROR: No se encontraron ni 'acpype' ni 'antechamber'/'parmchk2'." >&2
  exit 1
fi
"""
        cofactor_blocks.append(block.strip())

    prefix = f"{clean_dir}/" if clean_dir else ""
    includes_lines = [
        f'#include "{prefix}{c.mol_name.strip().upper()}.acpype/{c.mol_name.strip().upper()}_GMX.itp"'
        for c in organic_cofactors
    ]
    includes_lines.extend([f'#include "{prefix}{i.resolved_itp_filename()}"' for i in ions])

    molecules_lines = [f"{c.mol_name.strip().upper():<16s} {c.count}" for c in organic_cofactors]
    molecules_lines.extend([f"{i.resname.strip().upper():<16s} {i.count}" for i in ions])

    body_cofactors = "\n\n".join(cofactor_blocks) if cofactor_blocks else 'echo "No hay cofactores orgánicos en la lista."'
    includes_str = "\n".join(includes_lines) if includes_lines else "; Sin inclusiones adicionales"
    molecules_str = "\n".join(molecules_lines) if molecules_lines else "; Sin moléculas adicionales"

    return f"""#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Script genérico generado por BioDock para cofactores/iones en el superordenador
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${{BASH_SOURCE[0]}}")" && pwd)"
cd "$SCRIPT_DIR"

{hpc_setup_cmd}

CHARGE_METHOD="{charge_method}"
ATOM_TYPE="{atom_type}"

{body_cofactors}

cat <<'EOF'

------------------------------------------------------------------------------
Resumen para integrar en tu topol.top de GROMACS (desde la raíz del proyecto):

1. Añade las inclusiones antes de la sección [ system ]:
{includes_str}

2. Añade los recuentos en la sección [ molecules ]:
{molecules_str}

3. Verifica la carga neta total del sistema antes de neutralizar/solvatar.
------------------------------------------------------------------------------
EOF
"""


def inject_cofactors_into_gmx_zip(
    base_zip_bytes: bytes,
    ion_specs: list[IonCofactorSpec],
    organic_specs: list[OrganicCofactorSpec],
    hpc_script_text: str | None = None,
    cofactor_pdb_files: dict[str, str | bytes] | None = None,
    subdir: str = "cofactors_hpc",
) -> bytes:
    """
    Añade los .itp de iones, los .pdb de cofactores (si se proporcionan),
    el script HPC (prepare_cofactors_hpc.sh) y el README al ZIP de GROMACS.
    """
    cofactor_pdb_files = cofactor_pdb_files or {}
    if not ion_specs and not organic_specs and not cofactor_pdb_files:
        return base_zip_bytes

    clean_sub = subdir.strip("/ ")
    existing_names = set()
    out_buf = io.BytesIO()

    with zipfile.ZipFile(io.BytesIO(base_zip_bytes), "r") as zin, zipfile.ZipFile(
        out_buf, "w", compression=zipfile.ZIP_DEFLATED
    ) as zout:
        for item in zin.infolist():
            existing_names.add(item.filename)
            zout.writestr(item, zin.read(item.filename))

        def _write_unique(rel_path: str, content: str | bytes) -> None:
            target = f"{clean_sub}/{rel_path}" if clean_sub else rel_path
            if target not in existing_names:
                zout.writestr(target, content)
                existing_names.add(target)

        # 1) .itp directos para iones monoatómicos
        for ion in ion_specs:
            _write_unique(ion.resolved_itp_filename(), build_ion_itp(ion))

        # 2) .pdb de cofactores/iones si están disponibles
        for pdb_name_file, pdb_content in cofactor_pdb_files.items():
            if pdb_content:
                clean_pdb_name = pdb_name_file.split("/")[-1]
                _write_unique(clean_pdb_name, pdb_content)

        # 3) Script para el superordenador
        if hpc_script_text and (organic_specs or ion_specs):
            _write_unique("prepare_cofactors_hpc.sh", hpc_script_text)

        # 4) README actualizado
        includes = [
            f'#include "{clean_sub}/{c.mol_name.strip().upper()}.acpype/{c.mol_name.strip().upper()}_GMX.itp"'
            for c in organic_specs
        ]
        includes += [f'#include "{clean_sub}/{i.resolved_itp_filename()}"' for i in ion_specs]
        molecules = [f"{c.mol_name.strip().upper():<16s} {c.count}" for c in organic_specs]
        molecules += [f"{i.resname.strip().upper():<16s} {i.count}" for i in ion_specs]
        known_charge = sum(c.net_charge * c.count for c in organic_specs) + sum(
            i.charge * i.count for i in ion_specs
        )

        prep_cmd = f"bash {clean_sub}/prepare_cofactors_hpc.sh" if clean_sub else "bash prepare_cofactors_hpc.sh"
        sub_label = f"`{clean_sub}/`" if clean_sub else "el directorio raíz del ZIP"

        readme_lines = [
            "INTEGRACIÓN DE COFACTORES / IONES EN GROMACS (HPC)",
            "=" * 52,
            "",
            f"1. Descomprime el ZIP en el HPC. Los archivos de cofactores e iones están en {sub_label}.",
            f"2. Verifica que los `.itp` de iones y los PDB de cofactores orgánicos estén presentes en {sub_label}.",
            "3. Al ejecutar `sbatch run_gromacs.sh` (o `bash run_gromacs.sh`), el script parametriza automáticamente los cofactores orgánicos con ACPYPE y llama a `python3 prepare_system.py add-cofactors` tras `pdb2gmx` para sincronizar coordenadas (`with_cofactors.gro`) y topología (`topol.top`) usando los recuentos indicados en este archivo.",
            f"   (Opcionalmente, si quieres parametrizar cofactores antes de lanzar el trabajo, puedes ejecutar `{prep_cmd}` en un entorno con ACPYPE / AmberTools).",
            "4. Revisa que `topol.top` incluya los `.itp` correspondientes antes de `[ system ]` y las entradas en `[ molecules ]`:",
            "   - Inclusiones:",
            *(f"     {inc}" for inc in (includes or ["(ninguno)"])),
            "   - Moléculas (formato `NOMBRE <cantidad>`):",
            *(f"     {mol}" for mol in (molecules or ["(ninguno)"])),
            "",
            f"Carga formal neta aportada por cofactores/iones configurados: {known_charge:+.2f}",
            "(Ten en cuenta esta carga formal al revisar la neutralización y la concentración salina en `genion`).",
        ]
        _write_unique("README_COFACTORES.txt", "\n".join(readme_lines) + "\n")

    return out_buf.getvalue()


def update_topol_and_run_script(
    topol_text: str,
    run_script_text: str,
    ion_specs: list[IonCofactorSpec],
    organic_specs: list[OrganicCofactorSpec],
    cofactors_dir: str = "cofactors_hpc",
    charge_method: str = "bcc",
    atom_type: str = "gaff2",
) -> tuple[str, str]:
    """
    Actualiza topol.top con los #include y entradas en [ molecules ] para
    cofactores orgánicos e iones, dejando run_script_text sin modificar.
    """
    if not ion_specs and not organic_specs:
        return topol_text, run_script_text

    clean_dir = cofactors_dir.strip("/ ")
    prefix = f"{clean_dir}/" if clean_dir else ""

    include_lines: list[str] = []
    mol_entries: list[tuple[str, int]] = []

    for cof in organic_specs:
        mol_name = cof.mol_name.strip().upper()
        itp_rel = f"{prefix}{mol_name}.acpype/{mol_name}_GMX.itp"
        include_lines.append(f'#include "{itp_rel}"')
        mol_entries.append((mol_name, int(cof.count)))

    for ion in ion_specs:
        res_name = ion.resname.strip().upper()
        itp_rel = f"{prefix}{ion.resolved_itp_filename()}"
        include_lines.append(f'#include "{itp_rel}"')
        mol_entries.append((res_name, int(ion.count)))

    updated_topol = topol_text or ""
    if not updated_topol.strip():
        return updated_topol, run_script_text

    missing_includes = [inc for inc in include_lines if inc not in updated_topol]
    if missing_includes:
        inc_block = "\n".join(missing_includes) + "\n\n"
        if re.search(r"^\s*\[\s*system\s*\]", updated_topol, flags=re.MULTILINE):
            updated_topol = re.sub(
                r"(^\s*\[\s*system\s*\])",
                inc_block + r"\1",
                updated_topol,
                count=1,
                flags=re.MULTILINE,
            )
        elif re.search(r"^\s*\[\s*molecules\s*\]", updated_topol, flags=re.MULTILINE):
            updated_topol = re.sub(
                r"(^\s*\[\s*molecules\s*\])",
                inc_block + r"\1",
                updated_topol,
                count=1,
                flags=re.MULTILINE,
            )
        else:
            updated_topol = updated_topol.rstrip() + "\n\n" + inc_block

    if mol_entries and re.search(r"^\s*\[\s*molecules\s*\]", updated_topol, flags=re.MULTILINE):
        lines = updated_topol.splitlines()
        out_lines: list[str] = []
        in_molecules = False
        added_mols = False
        existing_mol_names: set[str] = set()

        for line in lines:
            stripped = line.strip()
            if re.match(r"^\[\s*molecules\s*\]$", stripped):
                in_molecules = True
                out_lines.append(line)
                continue

            if in_molecules and not stripped.startswith("[") and stripped and not stripped.startswith(";"):
                existing_mol_names.add(stripped.split()[0].upper())

            if in_molecules and stripped.startswith("[") and stripped.endswith("]"):
                if not added_mols:
                    for m_name, m_cnt in mol_entries:
                        if m_name not in existing_mol_names:
                            out_lines.append(f"{m_name:<16s} {m_cnt}")
                    added_mols = True
                in_molecules = False

            out_lines.append(line)

        if in_molecules and not added_mols:
            for m_name, m_cnt in mol_entries:
                if m_name not in existing_mol_names:
                    out_lines.append(f"{m_name:<16s} {m_cnt}")

        updated_topol = "\n".join(out_lines) + ("\n" if updated_topol.endswith("\n") else "")

    return updated_topol, run_script_text


# ---PESTAÑAS ---

with tab1:
    with st.container(border=True):
        st.markdown("#### 📥 Cargar o cambiar estructura proteica")
        col_input1, col_input2 = st.columns([1, 2])

        with col_input1:
            input_method = st.radio(
                "Método de entrada:",
                ["Código PDB (Ej. 1HSG, 4AKE)",
                 "Subir archivo local (.pdb / .cif)",
                 "Secuencia de aminoácidos (Generar scripts para HPC / Colab)",
                 "Auditor de Confianza IA (Boltz-2 / AlphaFold 3)"],
                key="input_method"
            )

        with col_input2:
            if input_method == "Código PDB (Ej. 1HSG, 4AKE)":
                def _trigger_fetch():
                    st.session_state["do_fetch_pdb"] = True

                c_code, c_btn = st.columns([2, 1])
                with c_code:
                    pdb_code = st.text_input(
                        "Código PDB:",
                        value="1HSG",
                        key="pdb_code_input",
                        on_change=_trigger_fetch
                    ).strip()

                with c_btn:
                    st.markdown("<br>", unsafe_allow_html=True)
                    btn_fetch = st.button("Buscar en RCSB", type="primary")

                if btn_fetch or st.session_state.get("do_fetch_pdb", False):
                    st.session_state["do_fetch_pdb"] = False

                    if pdb_code:
                        with st.spinner("Descargando estructura..."):
                            data = fetch_pdb_from_web(pdb_code)
                            if data:
                                st.session_state["raw_pdb"] = data
                                st.session_state["pdb_name"] = pdb_code.upper()
                                st.session_state["is_plddt"] = False
                                protein_name = extract_molecule_name(data, default_code=pdb_code)
                                st.session_state["molecule_title"] = protein_name
                                st.session_state.pop("rec_prep", None)
                                st.session_state.pop("lig_prep", None)
                                st.session_state.pop("last_uploaded_hash", None)
                                st.success(f"¡Estructura de '{protein_name}' cargada con éxito!")
                                st.rerun()
                            else:
                                st.error("Error al descargar el PDB.")

            elif input_method == "Subir archivo local (.pdb / .cif)":
                uploaded_file = st.file_uploader(
                    "Sube tu archivo estructural (.pdb, .ent, .cif, .mmcif):",
                    type=["pdb", "ent", "cif", "mmcif"],
                    key="local_pdb_up"
                )
                if uploaded_file is not None:
                    file_bytes = uploaded_file.getvalue()
                    file_hash = hashlib.md5(file_bytes).hexdigest()
                    ext = uploaded_file.name.rsplit(".", 1)[-1].lower() if "." in uploaded_file.name else "pdb"
                    base_local = safe_name(uploaded_file.name.rsplit(".", 1)[0], "proteina")
                    raw_original_text = file_bytes.decode("utf-8", errors="ignore")

                    def _apply_cif_overrides_if_needed(cif_text: str, f_hash: str):
                        parser = MMCIFParser(QUIET=True)
                        struct_tmp = parser.get_structure("tmp_ligs", io.StringIO(cif_text))
                        all_raw = []
                        detected_unconv = []
                        for m in struct_tmp:
                            for ch in m:
                                for res in ch:
                                    rn = res.resname.strip().upper()
                                    if rn:
                                        all_raw.append(rn)
                                        if len(rn) > 3 and rn not in detected_unconv:
                                            detected_unconv.append(rn)

                        if detected_unconv:
                            default_map, _ = normalize_resnames_map(all_raw)
                            overrides = render_unconventional_ligand_dialog(
                                detected_unconv,
                                default_map=default_map,
                                key_prefix=f"unconv_lig_{f_hash[:8]}",
                            )
                            if overrides != st.session_state.get("unconv_lig_applied"):
                                conv_res = cif_to_clean_pdb_str(cif_text, overrides=overrides)
                                updated_pdb = conv_res[0] if isinstance(conv_res, tuple) else conv_res
                                if "ATOM  " in updated_pdb or "HETATM" in updated_pdb:
                                    st.session_state["raw_pdb"] = updated_pdb
                                    st.session_state["unconv_lig_applied"] = dict(overrides)
                                    st.session_state["is_plddt"] = detect_is_plddt(updated_pdb, updated_pdb)
                                    st.session_state.pop("rec_prep", None)
                                    st.session_state.pop("lig_prep", None)
                                    st.rerun()

                    # 1. Carga inicial solo cuando es un archivo nuevo o distinto
                    if st.session_state.get("last_uploaded_hash") != file_hash:
                        try:
                            if ext in ("cif", "mmcif"):
                                text_data, _ = load_ai_structure_and_plddt(uploaded_file.name, file_bytes)
                                title_local = f"{base_local} (mmCIF / Boltz-2)"
                                is_ai_scale = detect_is_plddt(text_data, text_data)
                            else:
                                text_data = raw_original_text
                                title_local = extract_molecule_name(text_data, default_code=base_local)
                                is_ai_scale = detect_is_plddt(text_data, text_data)

                            if "ATOM  " in text_data or "HETATM" in text_data:
                                st.session_state["raw_pdb"] = text_data
                                st.session_state["pdb_name"] = base_local
                                st.session_state["is_plddt"] = is_ai_scale
                                st.session_state["molecule_title"] = title_local
                                st.session_state["last_uploaded_hash"] = file_hash
                                st.session_state.pop("unconv_lig_overrides", None)
                                st.session_state.pop("unconv_lig_applied", None)
                                st.session_state.pop("rec_prep", None)
                                st.session_state.pop("lig_prep", None)
                                st.session_state.pop("separated_ligands", None)
                                st.rerun()
                            else:
                                st.error("El archivo subido no contiene registros ATOM/HETATM válidos.")
                        except Exception as e:
                            st.error(f"No se pudo procesar el archivo estructural: {e}")

                    # 2. Detección de nombres no convencionales (>3 chars) para archivos .cif / .mmcif
                    if ext in ("cif", "mmcif") and st.session_state.get("last_uploaded_hash") == file_hash:
                        _apply_cif_overrides_if_needed(raw_original_text, file_hash)
                else:
                    st.caption("Formatos soportados: `.pdb`, `.ent`, `.cif` o `.mmcif` (RCSB, Boltz-2, AlphaFold 3, modelos homólogos).")

            elif input_method == "Secuencia de aminoácidos (Generar scripts para HPC / Colab)":
                st.markdown("### 🧬 Generador Multi-Entidad para Superordenador (HPC / Colab)")
                st.info(
                    "Configura complejos monoméricos, homodímeros, complejos proteína–proteína o "
                    "proteína–ligando para **Boltz-2**, **AlphaFold2** y **Rosetta**."
                )

                # --- 1. CADENAS PROTEICAS ---
                st.markdown("#### 1. Cadenas proteicas")
                n_chains = st.number_input(
                    "Número de entidades proteicas distintas:",
                    min_value=1,
                    max_value=10,
                    value=1,
                    step=1,
                    key="hpc_n_chains",
                    help="Usa 1 para un monómero u homodímero (indicando ids A,B), o ≥2 para complejos heteroméricos."
                )

                protein_entries = []
                default_ids = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"]

                for idx in range(int(n_chains)):
                    with st.container(border=True):
                        c_id, c_seq = st.columns([1, 3])
                        with c_id:
                            raw_ids = st.text_input(
                                f"ID(s) de cadena #{idx + 1}:",
                                value=default_ids[idx] if idx < len(default_ids) else f"P{idx + 1}",
                                key=f"hpc_chain_id_{idx}",
                                help="Para un homodímero con la misma secuencia, escribe: A, B"
                            )
                        with c_seq:
                            raw_seq = st.text_area(
                                f"Secuencia entidad #{idx + 1} (1 letra):",
                                value="",
                                placeholder="MKTAYIAKQRQISFVKSHF...",
                                height=95,
                                key=f"hpc_chain_seq_{idx}"
                            )
                        clean_ids = [x.strip().upper() for x in raw_ids.split(",") if x.strip()]
                        clean_seq = "".join(raw_seq.split()).upper()
                        if clean_seq:
                            protein_entries.append({
                                "ids": clean_ids or [default_ids[idx]],
                                "sequence": clean_seq
                            })
                # --- 2. LIGANDOS OPCIONALES (SMILES) ---
                st.markdown("#### 2. Ligandos pequeños opcionales (Boltz-2)")
                add_ligands = st.checkbox(
                    "Incluir ligando(s) en el complejo (SMILES)",
                    value=False,
                    key="hpc_add_ligands"
                )

                ligand_entries = []
                if add_ligands:
                    n_ligs = st.number_input(
                        "Número de ligandos:",
                        min_value=1,
                        max_value=6,
                        value=1,
                        step=1,
                        key="hpc_n_ligs"
                    )
                    default_lig_ids = ["L", "M", "N", "O", "P", "Q"]
                    for l_idx in range(int(n_ligs)):
                        c_lid, c_lsmi = st.columns([1, 3])
                        with c_lid:
                            l_id = st.text_input(
                                f"ID ligando #{l_idx + 1}:",
                                value=default_lig_ids[l_idx] if l_idx < len(default_lig_ids) else f"L{l_idx + 1}",
                                key=f"hpc_lig_id_{l_idx}"
                            ).strip().upper()
                        with c_lsmi:
                            l_smi = st.text_input(
                                f"SMILES ligando #{l_idx + 1}:",
                                value="",
                                placeholder="CC(=O)Oc1ccccc1C(=O)O",
                                key=f"hpc_lig_smi_{l_idx}"
                            ).strip()
                        if l_smi:
                            ligand_entries.append({
                                "id": l_id or default_lig_ids[l_idx],
                                "smiles": l_smi
                            })

                # --- 3. PARÁMETROS SLURM ---
                st.markdown("#### 3. Configuración del trabajo en el clúster (SLURM)")
                col_h1, col_h2 = st.columns(2)
                with col_h1:
                    protein_tag = st.text_input(
                        "Nombre/ID del trabajo:",
                        value="complex_model",
                        key="hpc_protein_tag"
                    ).strip().replace(" ", "_")
                with col_h2:
                    hpc_partition = st.text_input(
                        "Partición SLURM (opcional):",
                        value="",
                        placeholder="ej. gpu",
                        key="hpc_partition",
                        help="Déjalo en blanco para usar la partición por defecto de tu clúster."
                    ).strip()

                # --- 4. GENERACIÓN DE ARCHIVOS ---
                if protein_entries:
                    expanded_chains = []
                    for entry in protein_entries:
                        for cid in entry["ids"]:
                            expanded_chains.append((cid, entry["sequence"]))

                    is_multimer = len(expanded_chains) > 1

                    yaml_lines = ["version: 1", "sequences:"]
                    for entry in protein_entries:
                        if len(entry["ids"]) == 1:
                            id_fmt = entry["ids"][0]
                        else:
                            id_fmt = "[" + ", ".join(entry["ids"]) + "]"
                        yaml_lines.append("  - protein:")
                        yaml_lines.append(f"      id: {id_fmt}")
                        yaml_lines.append(f"      sequence: {entry['sequence']}")

                    for lig in ligand_entries:
                        safe_smi = lig["smiles"].replace("'", "''")
                        yaml_lines.append("  - ligand:")
                        yaml_lines.append(f"      id: {lig['id']}")
                        yaml_lines.append(f"      smiles: '{safe_smi}'")

                    if ligand_entries:
                        yaml_lines.append("properties:")
                        yaml_lines.append("  - affinity:")
                        yaml_lines.append(f"      binder: {ligand_entries[0]['id']}")

                    boltz_yaml = "\n".join(yaml_lines) + "\n"

                    st.markdown("---")
                    st.markdown("#### 📦 Archivos listos para descargar y ejecutar en HPC o Colab:")

                    with st.expander("👁️ Vista previa del archivo `.yaml` (Boltz-2)", expanded=True):
                        st.code(boltz_yaml, language="yaml")

                    st.markdown("##### 1. Boltz-2 (Formato YAML multi-entidad + Script SLURM)")
                    part_line_hpc = f"#SBATCH --partition={hpc_partition}\n" if hpc_partition else ""
                    boltz_slurm = f"""#!/bin/bash
                   
#SBATCH --job-name=boltz_{protein_tag}
{part_line_hpc}#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=boltz_{protein_tag}_%j.log

# --- 1. CARGAR ANACONDA Y TU ENTORNO BOLTZ-2 ---
module purge
module load anaconda/anaconda3-26
eval "$(conda shell.bash hook)"
conda activate boltz_env

# --- 2. PREPARAR DIRECTORIO DE TRABAJO EN TU ESPACIO DISPONIBLE ---
config_file={protein_tag}.yaml
WORK_DIR="${{SLURM_SUBMIT_DIR}}/tmp_${{SLURM_JOB_ID}}"
mkdir -p "${{WORK_DIR}}"
mkdir -p "$HOME/Boltz/boltz_cache"
cp "${{SLURM_SUBMIT_DIR}}/${{config_file}}" "${{WORK_DIR}}/"
cd "${{WORK_DIR}}"

echo "Host: $(hostname)"; which boltz; nvidia-smi

# --- 3. EJECUTAR BOLTZ-2 ---
boltz predict "${{config_file}}" \\
    --accelerator gpu \\
    --devices 1 \\
    --use_msa_server \\
    --no_kernels \\
    --cache "$HOME/Boltz/boltz_cache" \\
    --out_dir "${{WORK_DIR}}/out" \\
    > boltz_run.log 2>&1

EXIT_CODE=$?
echo "Código de salida: $EXIT_CODE"
cat boltz_run.log

# --- 4. RECUPERAR RESULTADOS Y LIMPIAR TEMPORAL ---
cp -av "${{WORK_DIR}}/out" "${{WORK_DIR}}/boltz_run.log" "${{SLURM_SUBMIT_DIR}}/"
cd "${{SLURM_SUBMIT_DIR}}"
rm -rf "${{WORK_DIR}}"
exit $EXIT_CODE
"""
                    boltz_ipynb = build_boltz_colab_notebook(protein_tag, boltz_yaml)
                    boltz_zip = zip_bytes({
                        f"{protein_tag}.yaml": boltz_yaml,
                        f"run_boltz_{protein_tag}.sh": boltz_slurm,
                        f"Boltz2_Colab_{protein_tag}.ipynb": boltz_ipynb,
                    })

                    col_b1, col_b2, col_b3 = st.columns(3)
                    with col_b1:
                        st.download_button(
                            label="📥 Descargar `config.yaml` (Boltz-2)",
                            data=boltz_yaml,
                            file_name=f"{protein_tag}.yaml",
                            mime="text/yaml",
                            width='stretch'
                        )
                    with col_b2:
                        st.download_button(
                            label="📥 Descargar `job_boltz.sh` (SLURM)",
                            data=boltz_slurm,
                            file_name=f"run_boltz_{protein_tag}.sh",
                            mime="text/x-sh",
                            width='stretch'
                        )
                    with col_b3:
                        st.download_button(
                            label="📓 `Colab.ipynb` (Sin HPC)",
                            data=boltz_ipynb.encode("utf-8"),
                            file_name=f"Boltz2_Colab_{protein_tag}.ipynb",
                            mime="application/x-ipynb+json",
                            width='stretch'
                        )

                    af2_preset = "multimer" if is_multimer else "monomer"
                    st.markdown(f"##### 2. AlphaFold2 (FASTA + Script SLURM · modo `{af2_preset}`)")
                    if ligand_entries:
                        st.caption("⚠️ Nota: AlphaFold2 solo modela cadenas proteicas; los ligandos SMILES se omiten en su FASTA.")

                    af2_fasta = "".join(
                        f">{protein_tag}_chain_{cid}\n{seq}\n" for cid, seq in expanded_chains
                    )

                    af2_slurm = f"""#!/bin/bash
#SBATCH --job-name=af2_{protein_tag}
{part_line_hpc}#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=af2_{protein_tag}_%j.log

module load AlphaFold/2.3.1-foss-2022a

echo "Iniciando AlphaFold2 ({af2_preset}) para {protein_tag}..."

run_alphafold.py \\
  --fasta_paths={protein_tag}.fasta \\
  --output_dir=./output_af2 \\
  --max_template_date=2025-01-01 \\
  --model_preset={af2_preset} \\
  --use_gpu_relax=True

echo "¡Completado!"
"""
                    col_a1, col_a2 = st.columns(2)
                    with col_a1:
                        st.download_button(
                            label="📥 Descargar `sequence.fasta` (AF2)",
                            data=af2_fasta,
                            file_name=f"{protein_tag}.fasta",
                            mime="text/plain",
                            width='stretch'
                        )
                    with col_a2:
                        st.download_button(
                            label="📥 Descargar `job_af2.sh` (SLURM)",
                            data=af2_slurm,
                            file_name=f"run_af2_{protein_tag}.sh",
                            mime="text/x-sh",
                            width='stretch'
                        )

                    st.markdown("##### 3. Rosetta (Flags para Modelado/Relajación + SLURM)")
                    rosetta_flags = (
                        f"# Rosetta Flags para {protein_tag}\n"
                        f"-in:file:fasta {protein_tag}.fasta\n"
                        f"-nstruct 10\n"
                        f"-out:file:fullatom\n"
                        f"-out:prefix rosetta_{protein_tag}_\n"
                    )
                    rosetta_slurm = f"""#!/bin/bash
#SBATCH --job-name=rosetta_{protein_tag}
{part_line_hpc}#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=rosetta_{protein_tag}_%j.log

module load Rosetta/3.15

echo "Ejecutando protocolo Relax de Rosetta..."

relax.default.linuxgccrelease @rosetta_{protein_tag}.flags

echo "¡Completado!"
"""
                    col_r1, col_r2 = st.columns(2)
                    with col_r1:
                        st.download_button(
                            label="📥 Descargar `rosetta.flags`",
                            data=rosetta_flags,
                            file_name=f"rosetta_{protein_tag}.flags",
                            mime="text/plain",
                            width='stretch'
                        )
                    with col_r2:
                        st.download_button(
                            label="📥 Descargar `job_rosetta.sh` (SLURM)",
                            data=rosetta_slurm,
                            file_name=f"run_rosetta_{protein_tag}.sh",
                            mime="text/x-sh",
                            width='stretch'
                        )
                else:
                    st.warning("⚠️ Introduce al menos una secuencia de aminoácidos arriba para generar los archivos de configuración.")

            elif input_method == "Auditor de Confianza IA (Boltz-2 / AlphaFold 3)":
                st.markdown("### 🛡️ Auditor de Confianza y Afinidad IA (Boltz-2 / AlphaFold 3)")
                st.info(
                    "Sube el modelo predicho (`.cif` o `.pdb`) y, opcionalmente, los archivos JSON devueltos por "
                    "Boltz-2 / AlphaFold 3 (`confidence_*.json` y `affinity_*.json`) para evaluar pTM, ipTM, pLDDT "
                    "y la afinidad de unión estimada."
                )

                c_ai1, c_ai2, c_ai3 = st.columns(3)
                with c_ai1:
                    up_ai_struct = st.file_uploader(
                        "1. Estructura predicha (.cif / .pdb):",
                        type=["cif", "mmcif", "pdb"],
                        key="ai_audit_struct"
                    )
                with c_ai2:
                    up_ai_json = st.file_uploader(
                        "2. Confianza (confidence_*.json, opcional):",
                        type=["json"],
                        key="ai_audit_json"
                    )
                with c_ai3:
                    up_ai_aff = st.file_uploader(
                        "3. Afinidad (affinity_*.json, opcional):",
                        type=["json"],
                        key="ai_audit_aff"
                    )

                if up_ai_struct is not None:
                    try:
                        norm_pdb, plddt_info = load_ai_structure_and_plddt(
                            up_ai_struct.name, up_ai_struct.getvalue()
                        )
                        json_metrics = {}
                        if up_ai_json is not None:
                            json_metrics = parse_ai_confidence_json(
                                up_ai_json.getvalue().decode("utf-8", errors="ignore")
                            )

                        aff_metrics = {}
                        if up_ai_aff is not None:
                            aff_metrics = parse_ai_affinity_json(
                                up_ai_aff.getvalue().decode("utf-8", errors="ignore")
                            )

                        n_chains_total = len(plddt_info["per_chain"])
                        has_ligands = plddt_info["n_lig_res"] > 0
                        is_complex = (n_chains_total > 1) or has_ligands

                        st.markdown("#### 📊 Indicadores de Calidad Estructural")
                        m1, m2, m3, m4 = st.columns(4)

                        ptm_val = json_metrics.get("ptm")
                        iptm_val = json_metrics.get("iptm")
                        lig_iptm = json_metrics.get("ligand_iptm")
                        prot_plddt = plddt_info.get("prot_plddt_mean")
                        lig_plddt = plddt_info.get("lig_plddt_mean")

                        m1.metric(
                            "pTM (Plegamiento global)",
                            f"{ptm_val:.3f}" if ptm_val is not None else "—",
                            delta="Excelente (>0.8)" if (ptm_val and ptm_val >= 0.8) else (
                                "Fiable (>0.5)" if (ptm_val and ptm_val >= 0.5) else ("Bajo (<0.5)" if ptm_val is not None else None)
                            ),
                            delta_color="normal" if (ptm_val and ptm_val >= 0.5) else "inverse"
                        )

                        if is_complex and iptm_val is not None:
                            m2.metric(
                                "ipTM (Interfaz)",
                                f"{iptm_val:.3f}",
                                delta="Alta (>0.8)" if iptm_val >= 0.8 else ("Moderada (0.6–0.8)" if iptm_val >= 0.6 else "Baja (<0.6)"),
                                delta_color="normal" if iptm_val >= 0.8 else ("off" if iptm_val >= 0.6 else "inverse")
                            )
                        else:
                            m2.metric(
                                "ipTM (Interfaz)",
                                "N/A (Monómero)",
                                delta="Sin interfaz entre cadenas",
                                delta_color="off"
                            )

                        m3.metric(
                            "pLDDT medio (Proteína)",
                            f"{prot_plddt:.1f}" if prot_plddt is not None else "—",
                            delta=f"{plddt_info['bands']['very_high']}% >90" if prot_plddt else None
                        )
                        m4.metric(
                            "pLDDT medio (Ligando)",
                            f"{lig_plddt:.1f}" if lig_plddt is not None else "Sin ligando",
                            delta=f"lig-ipTM: {lig_iptm:.3f}" if (has_ligands and lig_iptm is not None) else (
                                "Alta (>85)" if (lig_plddt and lig_plddt >= 85) else ("Revisar (<85)" if lig_plddt else None)
                            ),
                            delta_color="normal" if (lig_plddt and lig_plddt >= 85) else ("off" if not has_ligands else "inverse")
                        )

                        # --- BLOQUE DE AFINIDAD DE UNIÓN (BOLTZ-2) ---
                        if aff_metrics:
                            st.markdown("#### 🧪 Predicción de Afinidad de Unión (Boltz-2)")
                            a1, a2, a3, a4 = st.columns(4)

                            prob_b = aff_metrics.get("prob_binary")
                            pred_v = aff_metrics.get("pred_value")
                            dg_est = aff_metrics.get("dg_kcal")
                            ic50_s = aff_metrics.get("ic50_str")

                            a1.metric(
                                "Probabilidad de unión (Binder)",
                                f"{prob_b * 100:.1f}%" if prob_b is not None else "—",
                                delta="Alta (>80%)" if (prob_b is not None and prob_b >= 0.8) else (
                                    "Moderada (50–80%)" if (prob_b is not None and prob_b >= 0.5) else (
                                        "Baja (<50%)" if prob_b is not None else None
                                    )
                                ),
                                delta_color="normal" if (prob_b is not None and prob_b >= 0.8) else (
                                    "off" if (prob_b is not None and prob_b >= 0.5) else "inverse"
                                )
                            )
                            a2.metric(
                                "ΔG estimado (Boltz-2)",
                                f"{dg_est:.2f} kcal/mol" if dg_est is not None else "—",
                                delta="Fuerte (≤ -8.0)" if (dg_est is not None and dg_est <= -8.0) else (
                                    "Moderada" if dg_est is not None else None
                                ),
                                delta_color="normal" if (dg_est is not None and dg_est <= -8.0) else "off"
                            )
                            a3.metric(
                                "IC₅₀ estimada",
                                ic50_s if ic50_s is not None else "—",
                                delta=f"log₁₀(IC₅₀): {pred_v:.2f}" if pred_v is not None else None,
                                delta_color="off"
                            )
                            a4.metric(
                                "Valor bruto Boltz-2",
                                f"{pred_v:.3f}" if pred_v is not None else "—",
                                delta="Unidades: log₁₀(µM)",
                                delta_color="off"
                            )

                            # Advertencia si se subió por error un confidence_*.json en la ranura de afinidad
                            if prob_b is None and pred_v is None:
                                st.warning(
                                    "⚠️ El archivo JSON subido en la ranura de afinidad no contiene "
                                    "`affinity_probability_binary` ni `affinity_pred_value`. Asegúrate de subir "
                                    "el archivo `affinity_<nombre>.json`."
                                )
                            elif "ensemble_values" in aff_metrics:
                                ens_rows = []
                                probs_dict = dict(aff_metrics.get("ensemble_probs", []))
                                for idx_m, (k_v, v_val) in enumerate(aff_metrics["ensemble_values"], start=1):
                                    k_p = f"affinity_probability_binary{idx_m}"
                                    p_m = probs_dict.get(k_p)
                                    ens_rows.append({
                                        "Modelo del ensamble": f"Modelo #{idx_m}",
                                        "log₁₀(IC₅₀ µM)": round(v_val, 3),
                                        "IC₅₀ estimada": format_ic50_from_log10_um(v_val),
                                        "ΔG aprox. (kcal/mol)": round((6.0 - v_val) * 1.364, 2),
                                        "Prob. unión": f"{p_m * 100:.1f}%" if p_m is not None else "—",
                                    })
                                with st.expander("🔍 Desglose por modelo del ensamble de afinidad (Boltz-2)", expanded=False):
                                    st.dataframe(ens_rows, hide_index=True, width='stretch')
                                    st.caption(
                                        "Conversión oficial de Boltz-2: ΔG ≈ (6 − affinity_pred_value) × 1.364 kcal/mol. "
                                        "Para discriminar análogos muy cercanos, contrasta con AutoDock Vina (Pestaña 3/4) o dinámica molecular."
                                    )

                        if not is_complex:
                            if ptm_val is not None and ptm_val >= 0.80:
                                st.success(
                                    f"✅ **Monómero de muy alta confianza (pTM = {ptm_val:.3f}, pLDDT medio = {prot_plddt:.1f}):** "
                                    "Plegamiento global sólido y apto para usar como receptor en docking molecular (Pestaña 3) o dinámica molecular."
                                )
                            elif ptm_val is not None and ptm_val >= 0.50:
                                st.info(
                                    f"ℹ️ **Monómero con plegamiento global fiable (pTM = {ptm_val:.3f}):** "
                                    "Revisa en el visor 3D que las regiones flexibles (amarillo/naranja) no afecten al bolsillo de unión."
                                )
                            elif ptm_val is not None:
                                st.warning(
                                    f"⚠️ **Monómero con pTM bajo ({ptm_val:.3f}):** "
                                    "Posible incertidumbre en la orientación relativa entre dominios o regiones desordenadas extensas."
                                )
                        elif iptm_val is not None:
                            if iptm_val >= 0.80:
                                st.success("✅ **Interfaz de alta confianza (ipTM ≥ 0.80):** La geometría de unión entre subunidades/ligando es sólida para análisis de interacciones o dinámica molecular.")
                            elif iptm_val >= 0.60:
                                st.warning("⚠️ **Interfaz de confianza intermedia (0.60 ≤ ipTM < 0.80):** Conviene validar la pose mediante redocking con AutoDock Vina o relajación con dinámica molecular.")
                            else:
                                st.error("❌ **Interfaz de baja confianza (ipTM < 0.60):** Posible artefacto de colocación; no uses esta pose directamente sin validación experimental o docking independiente.")

                        b = plddt_info["bands"]
                        st.markdown(
                            f"""
                            <div style="margin: 8px 0 12px 0; font-size: 0.95rem;">
                                <strong>Distribución pLDDT proteína ({plddt_info['n_prot_res']} aa):</strong>&nbsp;&nbsp;
                                <span style="display:inline-block;width:12px;height:12px;background:#0053D6;border-radius:2px;vertical-align:middle;"></span>
                                <strong>&gt;90 (Muy alta):</strong> <code>{b['very_high']}%</code> &nbsp;·&nbsp;
                                <span style="display:inline-block;width:12px;height:12px;background:#65CBF3;border-radius:2px;vertical-align:middle;"></span>
                                <strong>70–90 (Confiable):</strong> <code>{b['confident']}%</code> &nbsp;·&nbsp;
                                <span style="display:inline-block;width:12px;height:12px;background:#FFDB13;border-radius:2px;vertical-align:middle;"></span>
                                <strong>50–70 (Baja):</strong> <code>{b['low']}%</code> &nbsp;·&nbsp;
                                <span style="display:inline-block;width:12px;height:12px;background:#FF7D45;border-radius:2px;vertical-align:middle;"></span>
                                <strong>&lt;50 (Muy baja):</strong> <code>{b['very_low']}%</code>
                            </div>
                            """,
                            unsafe_allow_html=True
                        )

                        chain_rows = []
                        chains_ptm_map = json_metrics.get("chains_ptm", {})
                        for cid, cinfo in plddt_info["per_chain"].items():
                            lig_str = ", ".join(f"{rn}{rnum} (pLDDT {sc})" for rn, rnum, sc in cinfo["ligands"]) or "—"
                            chain_rows.append({
                                "Cadena": cid,
                                "Residuos aa": cinfo["n_res"],
                                "pLDDT medio proteína": f"{cinfo['prot_mean']:.1f}" if cinfo["prot_mean"] is not None else "—",
                                "pTM cadena": f"{chains_ptm_map[cid]:.3f}" if cid in chains_ptm_map else "—",
                                "Ligandos / Heteroátomos": lig_str,
                            })
                        if chain_rows:
                            st.dataframe(chain_rows, hide_index=True, width='stretch')

                        st.markdown("#### 👁️ Mapa 3D de Confianza (Escala AlphaFold / Boltz)")
                        v_c1, v_c2 = st.columns(2)
                        with v_c1:
                            ai_show_lig = st.checkbox("Mostrar ligando en sticks (coloreado por pLDDT)", value=True, key="ai_show_lig")
                        with v_c2:
                            ai_spin = st.checkbox("Rotación automática", value=False, key="ai_spin")

                        ai_view = build_af_confidence_view(norm_pdb, show_ligand=ai_show_lig, spin=ai_spin)
                        showmol(ai_view, height=520, width=700)

                        st.markdown("#### 🚀 Continuar flujo en BioDock Studio")
                        act1, act2 = st.columns(2)
                        base_ai_name = safe_name(up_ai_struct.name.rsplit(".", 1)[0], "ai_model")

                        with act1:
                            st.download_button(
                                "📥 Descargar modelo convertido a .pdb (pLDDT en B-factor)",
                                data=norm_pdb.encode("utf-8"),
                                file_name=f"{base_ai_name}_plddt.pdb",
                                mime="text/plain",
                                width='stretch',
                                key="ai_dl_pdb"
                            )
                        with act2:
                            if st.button(
                                "🧬 Cargar como estructura activa (Visor / Docking / DM)",
                                type="primary",
                                width='stretch',
                                key="ai_load_active"
                            ):
                                st.session_state["raw_pdb"] = norm_pdb
                                st.session_state["pdb_name"] = base_ai_name
                                st.session_state["is_plddt"] = True
                                st.session_state["molecule_title"] = f"Modelo IA ({up_ai_struct.name})"
                                st.session_state.pop("rec_prep", None)
                                st.session_state.pop("lig_prep", None)
                                st.success("Modelo cargado en BioDock Studio.")
                                st.rerun()

                    except Exception as e:
                        st.error(f"No se pudo auditar el modelo IA: {e}")

    if not has_pdb:
        st.info("👆 Carga primero una estructura en la sección superior (código RCSB o archivo `.pdb` / `.cif`) para usar el visor 3D y limpiar la proteína.")
    else:
        col_vis, col_panel = st.columns([1.5, 1])

        with col_panel:
            st.markdown(f"### ⚙️ Panel de Limpieza: `{pdb_name}`")

            with st.container(border=True):
                st.markdown("**Opciones de Filtrado & Limpieza** (se aplican al instante)")
                selected_chains = st.multiselect(
                    "Cadenas a conservar:", all_chains, default=all_chains,
                    format_func=lambda c: f"{c} ({chain_summary[c]} aa)" if chain_summary[c] else f"{c} (sin proteína)",
                    key=f"chains_{pdb_name}",
                )
                remove_water = st.checkbox("Eliminar moléculas de agua (HOH)", value=True)
                remove_ions = st.checkbox("Eliminar iones y sales (Na, Cl, Mg...)", value=True)

                all_hets = get_structure_heterogens(raw_pdb)
                common_cofts = {"NAP", "NAD", "NDP", "FAD", "PQQ", "HEM", "CA", "ZN", "MG", "MN", "FE", "K", "NA", "CL", "PO4", "SO4"}
                default_retained = [h for h in all_hets if h in common_cofts]

                st.info(
                    "💡 **Consejo:** Marca abajo únicamente los cofactores (ej. NAP) e iones (ej. CA) que quieras "
                    "mantener fijos en la proteína. Los residuos no proteicos que **dejes desmarcados** se podrán "
                    "extraer y usar por separado como **ligando cristalográfico** en la preparación del docking."
                )

                selected_heterogens = st.multiselect(
                    "Residuos no proteicos encontrados (selecciona cuáles conservar en el receptor):",
                    options=all_hets,
                    default=default_retained,
                    key=f"auto_hets_{pdb_name}",
                )

                manual_hets_input = st.text_input(
                    "Otros cofactores / iones adicionales a conservar (códigos PDB, separados por comas):",
                    value="",
                    key=f"manual_hets_{pdb_name}",
                    help="Úsalo para introducir manualmente códigos de residuos adicionales."
                )

                manual_list = [c.strip().upper() for c in manual_hets_input.split(",") if c.strip()]
                retained_tuple = tuple(sorted(list(set(selected_heterogens + manual_list))))
                
                st.session_state["retained_cofactors"] = list(retained_tuple)

            if not selected_chains:
                st.warning("Selecciona al menos una cadena para mostrar el resumen y el visor 3D.")
                st.session_state["separated_ligands"] = []
                st.session_state["retained_cofactor_pdbs"] = {}
            else:
                result = process_pdb_structure(raw_pdb, tuple(selected_chains), remove_water, remove_ions, retained_tuple)
                lig_options = sorted({f"{n} {num}:{ch}" for n, num, ch in result["ligands"]})

                # Construir lista estructurada de residuos no conservados para usar como "ligando cristalográfico"
                separated_ligs = []
                for n, num, ch in sorted(set(result["ligands"]), key=lambda x: (x[2], x[1], x[0])):
                    single_pdb = extract_single_ligand(raw_pdb, n, int(num), ch)
                    if single_pdb.strip():
                        separated_ligs.append({
                            "label": f"{n} {num}:{ch}",
                            "resname": n,
                            "resnum": int(num),
                            "chain": ch,
                            "pdb_str": single_pdb,
                            "source_structure": pdb_name,
                        })
                st.session_state["separated_ligands"] = separated_ligs

                # Extraer PDBs de los cofactores/residuos retenidos para la pestaña 5 (GROMACS / HPC)
                retained_set = set(retained_tuple or ())
                retained_cofactor_pdbs: dict[str, str] = {}

                if retained_set and raw_pdb:
                    parser = PDB.PDBParser(QUIET=True)
                    struct_ret = parser.get_structure("ret_cof", io.StringIO(raw_pdb))
                    first_model = next(iter(struct_ret))
                    writer_ret = PDB.PDBIO()

                    instances_by_resname: dict[str, list[tuple[str, int, str, str]]] = {}
                    for ch in first_model:
                        if ch.id not in set(selected_chains):
                            continue
                        for res in ch:
                            rn = res.get_resname().strip()
                            if rn in retained_set:
                                resnum = res.get_id()[1]
                                icode = res.get_id()[2].strip()

                                class SingleRetSelect(PDB.Select):
                                    def accept_model(self, m):
                                        return m.id == first_model.id

                                    def accept_chain(self, c):
                                        return c.id == ch.id

                                    def accept_residue(self, r):
                                        return r.id == res.get_id()

                                buf_ret = io.StringIO()
                                writer_ret.set_structure(struct_ret)
                                writer_ret.save(buf_ret, SingleRetSelect())
                                pdb_block = buf_ret.getvalue().strip()
                                if pdb_block:
                                    instances_by_resname.setdefault(rn, []).append(
                                        (ch.id, resnum, icode, pdb_block + "\nEND\n")
                                    )

                    for rn, inst_list in instances_by_resname.items():
                        if len(inst_list) == 1:
                            retained_cofactor_pdbs[rn] = inst_list[0][3]
                        else:
                            for ch_id, rnum, ic, blk in inst_list:
                                tag = f"{rn}_{ch_id}_{rnum}{ic}".strip("_")
                                retained_cofactor_pdbs[tag] = blk
                            retained_cofactor_pdbs[rn] = "\n".join(x[3].rstrip() for x in inst_list) + "\n"

                st.session_state["retained_cofactor_pdbs"] = retained_cofactor_pdbs
                

                total_res = sum(len(v) for v in result["chains"].values())
                unique_ligands = {f"{n} {num}:{ch}" for n, num, ch in result["ligands"]}

                with st.container(border=True):
                    st.markdown("**Resumen Activo:**")
                    st.write(f"• **Cadenas activas:** `{', '.join(result['chains'].keys()) or 'Ninguna'}`")
                    st.write(f"• **Residuos de aminoácido:** `{total_res}`")
                    st.write(f"• **Aguas:** `{result['water']}` detectadas → "
                             f"{'eliminadas' if remove_water else 'conservadas'}")
                    st.write(f"• **Iones:** `{result['ions']}` detectados → "
                             f"{'eliminados' if remove_ions else 'conservados'}")
                    st.write(f"• **No proteicos separados (candidatos a ligando):** `{len(unique_ligands)}` "
                             f"{('(' + ', '.join(sorted(unique_ligands)) + ')') if unique_ligands else ''}")
                    st.caption(f"Estructura secundaria: {result['ss_source']}")

                st.markdown("#### 💾 Exportación y Paso a Docking")
                st.download_button(
                    label="📥 Descargar Proteína Limpia (.pdb)",
                    data=result["cleaned"].encode('utf-8'),
                    file_name=f"{pdb_name}_clean.pdb",
                    mime="text/plain",
                    type="primary",
                    width='stretch',
                )
                if result["ligand"].strip():
                    st.download_button(
                        label="📥 Descargar Residuos No Conservados (.pdb)",
                        data=result["ligand"].encode('utf-8'),
                        file_name=f"{pdb_name}_ligands_separated.pdb",
                        mime="text/plain",
                        width='stretch',
                    )
                    st.info(
                        f"🔗 **{len(separated_ligs)} entidad(es) no conservada(s)** disponible(s) en memoria "
                        "para seleccionar como **ligando cristalográfico** en la pestaña de preparación del docking."
                    )

        with col_vis:
            st.markdown("### 👁️ Visor 3D Interactivo")

            c_style, c_col = st.columns(2)
            with c_style:
                style_opt = st.selectbox("Estilo:", STYLE_OPTIONS)
            with c_col:
                color_opt = st.selectbox("Color:", COLOR_OPTIONS)

            c1, c2, c3, c4 = st.columns(4)
            with c1:
                show_protein = st.checkbox("Proteína", value=True)
            with c2:
                show_ligand = st.checkbox("Ligando", value=True)
            with c3:
                outline = st.checkbox("Contorno", value=False,
                                      help="Dibuja una línea blanca alrededor de las formas: separa las "
                                           "zonas que se solapan y da relieve a la estructura.")
            with c4:
                spin = st.checkbox("Girar", value=False)

            pk1, pk2 = st.columns([2, 1])
            with pk1:
                pocket_on = st.checkbox("Resaltar residuos del bolsillo (cercanos al ligando)", value=False)
            pocket_list = None
            if pocket_on:
                with pk2:
                    pocket_dist = st.slider("Distancia (Å)", 3.0, 8.0, 5.0, 0.5, key="pocket_dist")
                pk_opts = sorted({f"{n} {num}:{ch}" for n, num, ch in result["ligands"]})
                if pk_opts:
                    with pk1:
                        pk_lig = st.selectbox("Ligando de referencia del bolsillo:", pk_opts,
                                              key=f"pocket_lig_{pdb_name}")
                    pk_res, pk_rest = pk_lig.split(" ", 1)
                    pk_num, pk_chain = pk_rest.split(":")
                    pk_pdb = extract_single_ligand(raw_pdb, pk_res, int(pk_num), pk_chain)
                    pocket_list = pocket_residues(result["cleaned"], pk_pdb, pocket_dist)
                    st.caption(f"{len(pocket_list)} residuos a ≤ {pocket_dist:.1f} Å de {pk_lig}: " +
                               ", ".join(f"{r['resname']}{r['resnum']}" for r in pocket_list[:25]) +
                               ("…" if len(pocket_list) > 25 else ""))
                else:
                    st.caption("No hay ligando orgánico en las cadenas seleccionadas: no hay bolsillo que resaltar.")
            surf_opacity = 0.6
            if style_opt == "Superficie + Cartoon":
                surf_opacity = st.slider("Opacidad de la superficie", 0.1, 1.0, 0.6, 0.05)

            if color_opt == "Estructura secundaria":
                st.caption("🔴 Hélice α · 🟡 Lámina β · ⚫ Lazo")
            elif color_opt == "Propiedad del residuo":
                st.caption("🟠 Hidrofóbico · 🟢 Polar · 🔵 Básico (+) · 🔴 Ácido (−)")
            elif color_opt == "Factor B":
                if st.session_state.get("is_plddt", False):
                    st.caption("🔴 pLDDT bajo (<50) → 🔵 pLDDT alto (>90) [Escala IA detectada]")
                else:
                    st.caption("🔴 B alto (móvil, ≥80 Å²) → 🔵 B bajo (rígido, ≤10 Å²)")

            # ---- Interacciones ligando–proteína ----
            inter_data = None
            lig_inter_opts = sorted({f"{n} {num}:{ch}" for n, num, ch in result["ligands"]})
            if lig_inter_opts:
                show_inter = st.checkbox("Mostrar interacciones ligando–proteína", value=False)
                if show_inter:
                    ci1, ci2 = st.columns([1, 2])
                    with ci1:
                        sel_lig = st.selectbox("Ligando:", lig_inter_opts, key=f"inter_lig_{pdb_name}")
                    i_res, i_rest = sel_lig.split(" ", 1)
                    i_num, i_chain = i_rest.split(":")
                    with st.spinner("Analizando interacciones..."):
                        i_items, i_method, i_err = analyze_interactions(
                            raw_pdb, tuple(selected_chains), i_res, int(i_num), i_chain)
                    if i_err:
                        st.warning(i_err)
                    if i_items:
                        found = sorted({it["tipo"] for it in i_items})
                        with ci2:
                            chosen = st.multiselect("Tipos:", found, default=found,
                                                    key=f"inter_types_{pdb_name}_{sel_lig}")
                        show_labels = st.checkbox("Etiquetas de residuos", value=True)
                        inter_data = {
                            "items": [it for it in i_items if it["tipo"] in chosen],
                            "all_items": i_items,
                            "labels": show_labels,
                            "sel_lig": sel_lig,
                            "resname": i_res,
                            "resnum": int(i_num),
                            "chain": i_chain,
                        }
                        st.caption(f"Método: {i_method} · " +
                                   " ".join(f"{INTER_EMOJI.get(t, '▫️')} {t}" for t in chosen))
                    elif not i_err:
                        st.info("No se detectaron interacciones para este ligando.")

            all_nums = [r[1] for v in result["chains"].values() for r in v] or [1, 2]
            view_obj = build_3dmol_view(
                result["cleaned"], result["ligand"], style_opt, color_opt,
                show_protein, show_ligand, min(all_nums), max(all_nums),
                surf_opacity, pocket_list, outline, spin, inter_data,
                cofactors=retained_tuple
            )
            showmol(view_obj, height=560, width=700)

            with st.expander("📤 Exportar imagen PNG / ChimeraX / PyMOL", expanded=False):
                exp_tool1 = st.radio(
                    "Formato de exportación:",
                    ["Imagen PNG (alta resolución)", "ChimeraX (.cxc)", "PyMOL (.pse / .pml)"],
                    horizontal=True,
                    key=f"exp_tool_t1_{pdb_name}"
                )

                if exp_tool1 == "Imagen PNG (alta resolución)":
                    bg_opt1 = st.radio(
                        "Fondo de la imagen:",
                        ["Transparente", "Blanco", "Negro"],
                        horizontal=True,
                        key=f"bg_png_t1_{pdb_name}"
                    )
                    render_3d_png_capture_button(
                        filename=f"{pdb_name}_vista3D_{bg_opt1.lower()}.png",
                        key_suffix=f"t1_{pdb_name}",
                    )

                elif exp_tool1 == "ChimeraX (.cxc)":
                    if inter_data and inter_data.get("items"):
                        cpx_cx1 = build_complex_pdb(
                            raw_pdb, tuple(selected_chains),
                            inter_data["resname"], inter_data["resnum"], inter_data["chain"]
                        )
                        cxc_txt1 = build_chimerax_cxc(
                            inter_data["items"], f"/{inter_data['chain']}:{inter_data['resnum']}"
                        )
                        cx_zip1 = zip_files({
                            "complejo.pdb": cpx_cx1,
                            "interacciones.cxc": cxc_txt1,
                            "LEEME.txt": "Abre ChimeraX en esta carpeta y ejecuta: open interacciones.cxc\n"
                        })
                        st.download_button(
                            "📥 Descargar paquete ChimeraX (.zip)",
                            cx_zip1,
                            file_name=f"{pdb_name}_{inter_data['resname']}_chimerax.zip",
                            mime="application/zip",
                            type="primary",
                            width='stretch',
                            key=f"dl_cx_t1_{pdb_name}"
                        )
                    else:
                        st.info("Activa arriba «Mostrar interacciones ligando–proteína» para exportar el script con interacciones a ChimeraX.")

                else:
                    if inter_data and inter_data.get("items"):
                        cpx_dl = build_complex_pdb(
                            raw_pdb, tuple(selected_chains),
                            inter_data["resname"], inter_data["resnum"], inter_data["chain"]
                        )
                        pm_custom1 = pymol_ui("t1")
                        pse_key = f"pse_{pdb_name}_{inter_data['sel_lig']}"
                        if st.button("🧩 Generar sesión de PyMOL (.pse)", key=f"btn_{pse_key}"):
                            with st.spinner("Generando la sesión con PLIP + PyMOL..."):
                                st.session_state[pse_key] = export_pymol_session(
                                    cpx_dl,
                                    f"{inter_data['resname']}:{inter_data['chain']}:{inter_data['resnum']}",
                                    inter_data["all_items"],
                                    f"resn {inter_data['resname']} and chain {inter_data['chain']} and resi {inter_data['resnum']}",
                                    pymol_exe=pm_custom1
                                )
                        if pse_key in st.session_state:
                            pse_data, pse_name, pse_desc = st.session_state[pse_key]
                            st.download_button(
                                f"📥 Descargar {pse_name}", pse_data, file_name=pse_name,
                                mime="application/octet-stream", type="primary", key=f"dl_{pse_key}"
                            )
                            st.caption(pse_desc)
                    else:
                        st.info("Activa arriba «Mostrar interacciones ligando–proteína» para generar la sesión de PyMOL.")

            if inter_data and inter_data.get("items"):
                st.markdown("**Interacciones detectadas**")
                st.dataframe(
                    [{"Tipo": it["tipo"], "Residuo": f"{it['resname']}{it['resnum']}",
                      "Cadena": it["chain"], "Distancia (Å)": it["dist"]}
                     for it in sorted(inter_data["items"], key=lambda t: (t["chain"], t["resnum"], t["tipo"]))],
                    width='stretch', hide_index=True)

                with st.expander("🗺️ Mapa 2D de interacciones", expanded=False):
                    dark_map = st.checkbox("Fondo oscuro", value=True, key=f"map_dark_{pdb_name}")
                    smi_map = ensure_smiles(pdb_name, inter_data["sel_lig"], inter_data["resname"])
                    lig_pdb_map = extract_single_ligand(
                        raw_pdb, inter_data["resname"], inter_data["resnum"], inter_data["chain"]
                    )
                    mol_map = ligand_mol_for_map(lig_pdb_map, smi_map)
                    if mol_map is None:
                        st.warning("No se pudo construir la molécula del ligando para el mapa 2D.")
                    else:
                        try:
                            svg_map = interaction_map_svg(
                                mol_map, inter_data["items"],
                                title=f"{pdb_name} · {inter_data['sel_lig']}", dark=dark_map
                            )
                            st.markdown(svg_img_html(svg_map), unsafe_allow_html=True)
                            st.download_button(
                                "📥 Mapa 2D (.svg)", svg_map.encode("utf-8"),
                                file_name=f"{pdb_name}_{inter_data['resname']}_mapa2D.svg", mime="image/svg+xml",
                                key=f"dl_map_{pdb_name}"
                            )
                            if not smi_map.strip():
                                st.caption("Sin SMILES de referencia los enlaces se infieren por geometría "
                                           "(anillos sin dobles enlaces). Con red, la app lo descarga de RCSB.")
                        except Exception as e:
                            st.warning(f"No se pudo generar el mapa 2D: {e}")
                    cpx_dl2 = build_complex_pdb(
                        raw_pdb, tuple(selected_chains),
                        inter_data["resname"], inter_data["resnum"], inter_data["chain"]
                    )
                    st.download_button(
                        "📥 Complejo proteína–ligando (.pdb) para LigPlot+ / PyMOL",
                        cpx_dl2.encode("utf-8"), file_name=f"{pdb_name}_{inter_data['resname']}_complejo.pdb",
                        key=f"dl_cpx_{pdb_name}"
                    )
                    st.caption("LigPlot+ es una aplicación Java externa con licencia propia y no puede "
                               "integrarse en la app; este PDB sirve como entrada.")
    
                        
with tab2:
    if not has_pdb:
        st.info("👆 Carga primero una estructura en la pestaña **Visor 3D & Preparación** para analizar su secuencia y propiedades fisicoquímicas.")
    else:
        st.markdown("### 📊 Propiedades Fisicoquímicas, Metadatos RCSB y Secuencia")
        chains = result["chains"]

        if chains:
            # --- NUEVA SECCIÓN: METADATOS CRISTALOGRÁFICOS / RCSB ---
            rcsb_meta = extract_rcsb_metadata(raw_pdb)
            
            st.markdown("#### 🏛️ Información Cristalográfica / RCSB PDB")
            meta_c1, meta_c2, meta_c3 = st.columns(3)
            with meta_c1:
                st.markdown(f"**Clasificación:** `{rcsb_meta['classification']}`")
                st.markdown(f"**Método de determinación:** `{rcsb_meta['method']}`")
            with meta_c2:
                st.markdown(f"**Organismo:** `{rcsb_meta['organism']}`")
                st.markdown(f"**Resolución:** `{rcsb_meta['resolution']}`")
            with meta_c3:
                st.markdown(f"**Sistema de expresión:** `{rcsb_meta['expression_system']}`")
                st.markdown(f"**Mutaciones reportadas:** `{rcsb_meta['mutations']}`")

            # Indicador de proteína de membrana
            if rcsb_meta["is_membrane"]:
                clues_str = ", ".join(rcsb_meta["membrane_clues"]) if rcsb_meta["membrane_clues"] else "anotación funcional"
                st.info(f"🌐 **Predicción de tipo de proteína:** Clasificada probablemente como **Proteína de Membrana** (indicios detectados: *{clues_str}*). Ten en cuenta que para simulaciones de dinámica molecular requerirá una balsa lipídica o membrana bicapa.")
            else:
                st.success("💧 **Predicción de tipo de proteína:** Proteína globular / soluble estándar (no se han detectado marcadores típicos de membrana en los registros del PDB).")

            st.markdown("---")

            chain_id = st.selectbox("Seleccionar Cadena para análisis:", list(chains.keys()),
                                    key=f"tab2_chain_{pdb_name}")
            residues = chains[chain_id]
            sequence_str = "".join(r[0] for r in residues)
            props = calculate_protein_properties(sequence_str)

            if props:
                n_h = sum(1 for r in residues if r[2] == 'H')
                n_e = sum(1 for r in residues if r[2] == 'E')

                m1, m2, m3, m4 = st.columns(4)
                m1.metric("Longitud", f"{props['length']} aa")
                m2.metric("Peso Molecular", f"{props['mw_kDa']} kDa")
                m3.metric("Punto Isoeléctrico", f"{props['pi']}")
                m4.metric("Inestabilidad", f"{props['instability']}",
                          delta="Estable" if props['instability'] < 40 else "Inestable")

                m5, m6, m7 = st.columns(3)
                m5.metric("Aromaticidad", f"{props['aromaticity']} %")
                m6.metric("% Hélice α", f"{100 * n_h / len(residues):.1f} %")
                m7.metric("% Lámina β", f"{100 * n_e / len(residues):.1f} %")

            st.markdown(f"**Secuencia primaria — cadena {chain_id}** (H = hélice, E = lámina)")
            st.code(format_chain_block(residues), language=None)

            fasta = "".join(
                f">{pdb_name}_{cid}\n{''.join(r[0] for r in res)}\n" for cid, res in chains.items()
            )
            st.download_button("📥 Descargar FASTA (cadenas seleccionadas)", data=fasta,
                               file_name=f"{pdb_name}.fasta", mime="text/plain")
        else:
            st.warning("No se encontraron residuos de aminoácidos en las cadenas seleccionadas.")

with tab3:
    if not has_pdb:
        st.info("👆 Carga primero una estructura en la pestaña **Visor 3D & Preparación** para preparar el receptor y los ligandos.")
    else:
        st.markdown("### 🧪 Preparación para AutoDock Vina")
        st.caption("Añade hidrógenos según el pH, calcula cargas parciales (Gasteiger) y exporta "
                   "SDF / PDBQT. Las aguas se eliminan siempre en esta etapa.")

        missing = []
        if not HAS_OB:
            missing.append("openbabel-wheel")
        if not HAS_RDKIT:
            missing.append("rdkit")
        if not HAS_MEEKO:
            missing.append("meeko gemmi")
        if not HAS_PDB2PQR:
            missing.append("pdb2pqr")
        if missing:
            st.info("Librerías opcionales no instaladas: `pip install " + " ".join(missing) + "`. "
                    "Open Babel es imprescindible; RDKit mejora el ligando (órdenes de enlace), "
                    "Meeko genera el mejor PDBQT de ligando y PDB2PQR+PROPKA la mejor protonación de proteína.")
        if not HAS_OB:
            st.error("Esta pestaña necesita Open Babel (`pip install openbabel-wheel`).")
        else:
            ph = st.slider("pH de protonación", 4.0, 10.0, 7.4, 0.1)
            col_lig, col_rec = st.columns(2)

            # ---------------- LIGANDO ----------------
            with col_lig:
                st.markdown("#### 💊 Ligando → SDF / PDBQT")

                separated_from_t1 = st.session_state.get("separated_ligands", [])
                sep_map = {
                    f"{item['label']} [Separado]": item
                    for item in separated_from_t1
                }
                sep_keys = {
                    (item["resname"], int(item["resnum"]), str(item["chain"]))
                    for item in separated_from_t1
                }

                # Evita duplicar ligandos que ya vienen marcados como [Separado] desde la Pestaña 1
                base_lig_options = []
                for lbl in (lig_options or []):
                    try:
                        rn, rest = lbl.split(" ", 1)
                        rnum, ch = rest.split(":")
                        if (rn, int(rnum), ch) not in sep_keys:
                            base_lig_options.append(lbl)
                    except Exception:
                        base_lig_options.append(lbl)

                cryst_options = list(sep_map.keys()) + base_lig_options

                sources = (["Ligando cristalográfico del PDB"] if cryst_options else []) + \
                          ["Archivo externo (SDF, MOL2, PDB, SMI)", "SMILES pegados"]
                source = st.radio("Origen del ligando:", sources, key="lig_source")

                if source.startswith("Ligando cristalográfico"):
                    lig_label = st.selectbox("Ligando:", cryst_options, key=f"lig_{pdb_name}")

                    if lig_label in sep_map:
                        sep_item = sep_map[lig_label]
                        resname = sep_item["resname"]
                        resnum = int(sep_item["resnum"])
                        chain_id = sep_item["chain"]
                        cryst_lig_pdb = sep_item["pdb_str"]
                        st.caption(f"Origen: residuo no conservado en estructura `{sep_item.get('source_structure', pdb_name)}`.")
                    else:
                        resname, rest = lig_label.split(" ", 1)
                        resnum, chain_id = rest.split(":")
                        resnum = int(resnum)
                        cryst_lig_pdb = extract_single_ligand(raw_pdb, resname, resnum, chain_id)

                    smi_key = f"smiles_{pdb_name}_{lig_label}"
                    ensure_smiles(pdb_name, lig_label, resname)

                    def _refetch(k=smi_key, rn=resname):
                        st.session_state[k] = fetch_ligand_smiles(rn)

                    smiles = st.text_input("SMILES de referencia (para los órdenes de enlace):", key=smi_key)
                    st.button("🔎 Reintentar búsqueda en RCSB", on_click=_refetch, key=f"refetch_{smi_key}")
                    if not smiles.strip():
                        st.caption("Sin SMILES se infieren los enlaces por geometría (menos fiable). "
                                   "Pega uno si lo conoces.")

                    lig_sig = (pdb_name, lig_label, ph, smiles.strip())
                    if st.button("⚗️ Preparar ligando", type="primary", width='stretch',
                                 key="btn_lig"):
                        try:
                            with st.spinner("Preparando ligando..."):
                                lig_pdb = cryst_lig_pdb or extract_single_ligand(raw_pdb, resname, resnum, chain_id)
                                prep = prepare_ligand(lig_pdb, smiles, ph, resname)
                                prep["ok"] = True
                            st.session_state["lig_prep"] = (lig_sig, prep)
                            st.session_state["last_ligand_name"] = resname
                        except Exception as e:
                            st.session_state.pop("lig_prep", None)
                            st.error(f"No se pudo preparar el ligando: {e}")

                    stored = st.session_state.get("lig_prep")
                    if stored and stored[0] == lig_sig:
                        render_ligand_results([stored[1]], pdb_name, "cry", kind="cry")
                    elif stored:
                        st.caption("Los ajustes han cambiado: pulsa de nuevo «Preparar ligando».")

                else:
                    ext_data = None
                    if source.startswith("Archivo"):
                        up_lig = st.file_uploader("Ligando(s) externo(s):",
                                                  type=["sdf", "sd", "mol", "mol2", "pdb", "smi", "txt"],
                                                  key="ext_lig_file")
                        if up_lig is not None:
                            ext_data = (up_lig.name, up_lig.getvalue())
                        st.caption("Un SDF/MOL2/SMI puede contener varios ligandos (se preparan todos).")
                    else:
                        txt = st.text_area("SMILES (uno por línea; nombre opcional tras un espacio):",
                                           value="CC(=O)Oc1ccccc1C(=O)O aspirina", height=110, key="ext_smiles")
                        if txt.strip():
                            ext_data = ("pegado.smi", txt.encode("utf-8"))

                    if ext_data:
                        ext_sig = (hashlib.md5(ext_data[1]).hexdigest(), ext_data[0], ph)
                        if st.button("⚗️ Preparar ligando(s)", type="primary", width='stretch',
                                     key="btn_ext"):
                            try:
                                smi_list = []
                                if ext_data[0].lower().endswith((".smi", ".txt")):
                                    for raw_l in ext_data[1].decode("utf-8", errors="ignore").splitlines():
                                        raw_l = raw_l.strip()
                                        if raw_l and not raw_l.startswith("#"):
                                            smi_list.append(raw_l.split()[0])

                                mols = read_external_ligands(*ext_data)
                                if not mols:
                                    raise ValueError("No se encontró ninguna molécula en la entrada.")
                                results = []
                                bar = st.progress(0.0)
                                for k, (nm, om) in enumerate(mols):
                                    try:
                                        raw_smi = smi_list[k] if k < len(smi_list) else None
                                        r_ = prepare_external_ligand(om, nm, ph, smiles=raw_smi)
                                        r_["ok"] = True
                                    except Exception as e:
                                        r_ = {"name": nm, "ok": False, "error": str(e)[:150]}
                                    results.append(r_)
                                    bar.progress((k + 1) / len(mols))
                                bar.empty()
                                st.session_state["ext_prep"] = (ext_sig, results)
                                good = [x for x in results if x.get("ok")]
                                if good:
                                    st.session_state["last_ligand_name"] = good[0]["name"]
                            except Exception as e:
                                st.session_state.pop("ext_prep", None)
                                st.error(f"No se pudieron leer los ligandos: {e}")

                        stored = st.session_state.get("ext_prep")
                        if stored and stored[0] == ext_sig:
                            render_ligand_results(stored[1], pdb_name, "ext", kind="ext")
                        elif stored:
                            st.caption("Los ajustes han cambiado: pulsa de nuevo «Preparar ligando(s)».")

            # ---------------- RECEPTOR ----------------
            with col_rec:
                st.markdown("#### 🧬 Receptor → PDBQT")
                methods = (["PDB2PQR + PROPKA (recomendado)"] if HAS_PDB2PQR else []) + \
                          ["Open Babel (rápido)"]
                method = st.radio("Método de protonación:", methods, key="rec_method")
                rec_sig = (pdb_name, tuple(selected_chains), remove_ions, ph, method)

                if st.button("⚗️ Preparar receptor", type="primary", width='stretch',
                             key="btn_rec"):
                    try:
                        with st.spinner("Protonando y calculando cargas (puede tardar en proteínas grandes)..."):
                            rec = prepare_receptor(result["cleaned"], ph, method)
                        st.session_state["rec_prep"] = (rec_sig, rec)
                    except Exception as e:
                        st.session_state.pop("rec_prep", None)
                        st.error(f"No se pudo preparar el receptor: {e}")

                stored = st.session_state.get("rec_prep")
                if stored and stored[0] == rec_sig:
                    rec = stored[1]
                    for msg in rec["info"]:
                        st.write(msg)
                    a, b = st.columns(2)
                    a.metric("Átomos H", rec["n_h"])
                    b.metric("Átomos en PDBQT", rec["n_atoms_pdbqt"])
                    st.caption("PDBQT rígido: los H apolares se fusionan, como espera Vina.")
                    st.download_button("📥 Receptor (.pdbqt)", rec["pdbqt"].encode(),
                                       file_name=f"{pdb_name}_receptor.pdbqt", type="primary",
                                       width='stretch')
                    st.download_button("📥 Receptor protonado (.pdb)", rec["pdb"].encode(),
                                       file_name=f"{pdb_name}_receptor_H.pdb",
                                       width='stretch')
                elif stored:
                    st.caption("Los ajustes han cambiado: pulsa de nuevo «Preparar receptor».")

            # ---------------- CAJA DE DOCKING ----------------
            st.markdown("---")
            st.markdown("#### 📦 Caja de docking")

            box_opts = lig_options + ["Proteína completa (docking ciego)"]
            box_ref = st.selectbox("Centrar la caja en:", box_opts, key=f"boxref_{pdb_name}")
            if box_ref in lig_options:
                b_res, b_rest = box_ref.split(" ", 1)
                b_num, b_chain = b_rest.split(":")
                ref_pdb = extract_single_ligand(raw_pdb, b_res, int(b_num), b_chain)
                ref_pts = pdb_coords(ref_pdb)
                ref_name = b_res
                st.caption("Caja centrada en el ligando cristalográfico elegido (sitio activo conocido). "
                           "Ajusta margen, centro y tamaño; el visor se actualiza al instante.")
            else:
                ref_pdb = ""
                ref_pts = pdb_coords(result["cleaned"])
                ref_name = "blind"
                st.caption("La caja cubre toda la proteína (docking ciego). "
                           "Puedes reducirla y moverla a mano.")
            dock_name = st.session_state.get("last_ligand_name", ref_name)

            if ref_pts:
                pad = st.slider("Margen alrededor del ligando (Å)", 4.0, 20.0, 8.0, 0.5)
                mins = [min(p[i] for p in ref_pts) for i in range(3)]
                maxs = [max(p[i] for p in ref_pts) for i in range(3)]
                d_center = [(mins[i] + maxs[i]) / 2 for i in range(3)]
                d_size = [max(20.0, (maxs[i] - mins[i]) + 2 * pad) for i in range(3)]

                lp = st.session_state.get("last_prepared")
                lp_mol, lp_diam = None, 0.0
                if lp and HAS_RDKIT:
                    try:
                        import numpy as np
                        lp_mol = Chem.RemoveHs(Chem.MolFromMolBlock(lp["sdf"], removeHs=False))
                        _xyz_lp = np.array(lp_mol.GetConformer().GetPositions())
                        lp_diam = float(np.linalg.norm(_xyz_lp[:, None, :] - _xyz_lp[None, :, :], axis=2).max())
                    except Exception:
                        lp_mol = None

                col_ctrl, col_box = st.columns([1, 2])
                with col_ctrl:
                    kp = f"box_{pdb_name}_{safe_name(ref_name)}_{pad}"
                    st.markdown("**Centro (Å)**")
                    cx, cy, cz = (st.number_input(ax, value=float(round(d_center[i], 2)), step=0.5,
                                                  format="%.2f", key=f"{kp}_c{i}")
                                  for i, ax in enumerate(("x", "y", "z")))
                    st.markdown("**Tamaño (Å)**")
                    sx, sy, sz = (st.number_input(ax, value=float(round(d_size[i], 1)), min_value=5.0,
                                                  max_value=126.0, step=1.0, format="%.1f",
                                                  key=f"{kp}_s{i}")
                                  for i, ax in enumerate(("x", "y", "z")))
                    show_inside = st.checkbox("Resaltar residuos dentro de la caja", value=True)

                    volume = sx * sy * sz
                    st.caption(f"Volumen: {volume:,.0f} Å³")
                    if volume > 27000:
                        st.warning("Vina avisa con cajas > 27 000 Å³: la búsqueda pierde eficacia. "
                                   "Reduce la caja o sube `exhaustiveness`.")

                    show_prepared = False
                    if lp_mol is not None:
                        origen = "cristalográfico" if lp["kind"] == "cry" else "externo, centrado en la caja"
                        show_prepared = st.checkbox(f"Mostrar ligando preparado: {lp['name']} ({origen})",
                                                    value=True, key=f"show_prep_{pdb_name}")
                        st.caption(f"Tamaño del ligando ≈ {lp_diam:.1f} Å (distancia máxima entre átomos).")
                        if lp_diam > min(sx, sy, sz):
                            st.warning("El ligando es más largo que la dimensión menor de la caja: "
                                       "puede no caber en algunas orientaciones. Agranda la caja.")

                inside = {}
                if show_inside:
                    lo = (cx - sx / 2, cy - sy / 2, cz - sz / 2)
                    hi = (cx + sx / 2, cy + sy / 2, cz + sz / 2)
                    for l in result["cleaned"].splitlines():
                        if l.startswith("ATOM"):
                            try:
                                x, y, z = float(l[30:38]), float(l[38:46]), float(l[46:54])
                            except ValueError:
                                continue
                            if lo[0] <= x <= hi[0] and lo[1] <= y <= hi[1] and lo[2] <= z <= hi[2]:
                                inside.setdefault(l[21], set()).add(int(l[22:26]))

                with col_box:
                    bv = py3Dmol.view(width=700, height=520)
                    bv.setBackgroundColor('#000000')
                    bv.addModel(result["cleaned"], "pdb")
                    bv.setStyle({'model': 0}, {'cartoon': {'color': '#9aa0aa', 'opacity': 0.85}})
                    
                    # PINTAR COFACTORES EN STICKS DENTRO DE LA CAJA
                    if retained_tuple:
                        bv.addStyle({'model': 0, 'resn': list(retained_tuple)},
                                    {'stick': {'colorscheme': 'yellowCarbon', 'radius': 0.20}})
                    
                    for ch, resis in inside.items():
                        bv.addStyle({'model': 0, 'chain': ch, 'resi': sorted(resis)},
                                    {'stick': {'colorscheme': 'cyanCarbon', 'radius': 0.15}})
                    if ref_pdb:
                        bv.addModel(ref_pdb, "pdb")
                        bv.setStyle({'model': 1}, {'stick': {'colorscheme': 'greenCarbon', 'radius': 0.28}})
                    center_d = {'x': cx, 'y': cy, 'z': cz}
                    dims = {'w': sx, 'h': sy, 'd': sz}
                    bv.addBox({'center': center_d, 'dimensions': dims, 'color': '#19e3c5', 'opacity': 0.10})
                    bv.addBox({'center': center_d, 'dimensions': dims, 'color': '#19e3c5', 'wireframe': True})
                    
                    
                    if show_prepared and lp["kind"] == "ext":
                        from rdkit.Geometry import Point3D
                        m_show = Chem.Mol(lp_mol)
                        conf_s = m_show.GetConformer()
                        pos_s = conf_s.GetPositions()
                        cen_s = pos_s.mean(axis=0)
                        for i_a in range(m_show.GetNumAtoms()):
                            q = pos_s[i_a] - cen_s
                            conf_s.SetAtomPosition(i_a, Point3D(float(q[0] + cx), float(q[1] + cy),
                                                                float(q[2] + cz)))
                        bv.addModel(Chem.MolToMolBlock(m_show), "sdf")
                        bv.setStyle({'model': 2 if ref_pdb else 1},
                                    {'stick': {'colorscheme': 'magentaCarbon', 'radius': 0.25}})
                    bv.zoomTo()
                    # --- RENDERIZADO DEL VISOR CON TRIEDRO FIJO EN LA ESQUINA ---

                    viewer_html = bv._make_html()
                    m_var = re.search(r"var\s+(viewer_\w+)\s*=", viewer_html)
                    viewer_var = m_var.group(1) if m_var else "null"
                    cam_storage_key = f"biodock_cam_{pdb_name}"

                    corner_axes_hud = f"""
                    <div id="hud-axes-wrap" style="
                        position: fixed;
                        bottom: 14px;
                        left: 14px;
                        width: 112px;
                        height: 112px;
                        pointer-events: none;
                        z-index: 9999;
                        background: rgba(15, 23, 42, 0.65);
                        border: 1px solid rgba(148, 163, 184, 0.35);
                        border-radius: 10px;
                    ">
                        <canvas id="hud-axes-canvas" width="112" height="112"></canvas>
                    </div>
                    <script>
                    (function() {{
                        const canvas = document.getElementById("hud-axes-canvas");
                        if (!canvas) return;
                        const ctx = canvas.getContext("2d");
                        const STORAGE_KEY = "{cam_storage_key}";
                        let viewRestored = false;
                        let lastSavedStr = "";

                        function rotateByQuat(v, q) {{
                            const x = v[0], y = v[1], z = v[2];
                            const qx = q[0], qy = q[1], qz = q[2], qw = q[3];
                            const ix =  qw * x + qy * z - qz * y;
                            const iy =  qw * y + qz * x - qx * z;
                            const iz =  qw * z + qx * y - qy * x;
                            const iw = -qx * x - qy * y - qz * z;
                            return [
                                ix * qw + iw * -qx + iy * -qz - iz * -qy,
                                iy * qw + iw * -qy + iz * -qx - ix * -qz,
                                iz * qw + iw * -qz + ix * -qy - iy * -qx
                            ];
                        }}

                        function getActiveViewer() {{
                            if (typeof {viewer_var} !== "undefined" && {viewer_var}) return {viewer_var};
                            if (window.$3Dmol && $3Dmol.viewers) {{
                                const vals = Object.values($3Dmol.viewers);
                                if (vals.length > 0) return vals[0];
                            }}
                            return null;
                        }}

                        function loop() {{
                            const vObj = getActiveViewer();
                            let q = [0, 0, 0, 1];

                            if (vObj && typeof vObj.getView === "function") {{
                                // 1. Restaurar cámara previa una sola vez tras recargar la caja
                                if (!viewRestored) {{
                                    try {{
                                        const saved = window.parent.sessionStorage.getItem(STORAGE_KEY);
                                        if (saved) {{
                                            const parsed = JSON.parse(saved);
                                            if (Array.isArray(parsed) && parsed.length >= 8) {{
                                                vObj.setView(parsed);
                                                vObj.render();
                                            }}
                                        }}
                                    }} catch (e) {{}}
                                    viewRestored = true;
                                }}

                                // 2. Leer vista actual, actualizar triedro y guardar si el usuario movió la cámara
                                const view = vObj.getView();
                                if (view && view.length >= 8) {{
                                    q = [view[4], view[5], view[6], view[7]];
                                    const viewStr = JSON.stringify(view);
                                    if (viewStr !== lastSavedStr) {{
                                        lastSavedStr = viewStr;
                                        try {{
                                            window.parent.sessionStorage.setItem(STORAGE_KEY, viewStr);
                                        }} catch (e) {{}}
                                    }}
                                }}
                            }}

                            // 3. Dibujar triedro sincronizado
                            ctx.clearRect(0, 0, canvas.width, canvas.height);
                            const cx = 56, cy = 56, len = 34;

                            const axes = [
                                {{ label: "+X", vec: [1, 0, 0], color: "#ff4b4b" }},
                                {{ label: "+Y", vec: [0, 1, 0], color: "#2ecc71" }},
                                {{ label: "+Z", vec: [0, 0, 1], color: "#3b82f6" }}
                            ].map(a => {{
                                const r = rotateByQuat(a.vec, q);
                                return {{ ...a, rx: r[0], ry: r[1], rz: r[2] }};
                            }});

                            axes.sort((a, b) => a.rz - b.rz);

                            ctx.beginPath();
                            ctx.arc(cx, cy, 3, 0, Math.PI * 2);
                            ctx.fillStyle = "#f8fafc";
                            ctx.fill();

                            axes.forEach(a => {{
                                const ex = cx + a.rx * len;
                                const ey = cy - a.ry * len;

                                ctx.beginPath();
                                ctx.moveTo(cx, cy);
                                ctx.lineTo(ex, ey);
                                ctx.strokeStyle = a.color;
                                ctx.lineWidth = 2.6;
                                ctx.lineCap = "round";
                                ctx.stroke();

                                ctx.beginPath();
                                ctx.arc(ex, ey, 3.2, 0, Math.PI * 2);
                                ctx.fillStyle = a.color;
                                ctx.fill();

                                ctx.font = "bold 11px sans-serif";
                                ctx.fillStyle = a.color;
                                ctx.textAlign = "center";
                                ctx.textBaseline = "middle";
                                ctx.fillText(a.label, cx + a.rx * (len + 13), cy - a.ry * (len + 13));
                            }});

                            requestAnimationFrame(loop);
                        }}
                        requestAnimationFrame(loop);
                    }})();
                    </script>
                    """
                    components.html(viewer_html + corner_axes_hud, height=520, width=700)
                    
                    n_in = sum(len(v) for v in inside.values())
                    st.caption("🟢 Ligando cristalográfico · 🟣 Ligando externo (centrado) · "
                               "🔷 Caja y residuos dentro de ella"
                               + (f" ({n_in} residuos)" if show_inside else ""))

                cfg = (
                    f"receptor = {pdb_name}_receptor.pdbqt\n"
                    f"ligand = {dock_name}.pdbqt\n"
                    f"out = {dock_name}_out.pdbqt\n\n"
                    f"center_x = {cx:.3f}\n"
                    f"center_y = {cy:.3f}\n"
                    f"center_z = {cz:.3f}\n\n"
                    f"size_x = {sx:.1f}\n"
                    f"size_y = {sy:.1f}\n"
                    f"size_z = {sz:.1f}\n\n"
                    f"exhaustiveness = 8\n"
                    f"num_modes = 9\n"
                )
                st.session_state["box_params"] = ((cx, cy, cz), (sx, sy, sz))

                # --- SECCIÓN DE EXPORTACIÓN Y EJECUCIÓN (BATCH vs. INDIVIDUAL) ---
                st.markdown("---")
                stored_ext3 = st.session_state.get("ext_prep")
                ok_multi_ligs = (
                    [x for x in stored_ext3[1] if x.get("ok")]
                    if (stored_ext3 and st.session_state.get("lig_source", "").startswith(("Archivo", "SMILES")))
                    else []
                )

                rec_stored3 = st.session_state.get("rec_prep")
                rec_pdbqt3 = rec_stored3[1]["pdbqt"] if rec_stored3 else None

                if len(ok_multi_ligs) >= 2:
                    st.markdown(f"##### 🚀 Cribado Virtual Masivo en HPC / PC local ({len(ok_multi_ligs)} ligandos preparados)")
                    st.caption(
                        "Se han detectado múltiples ligandos externos. Genera un paquete ZIP listo para clúster HPC o PC local "
                        "con todos los `.pdbqt`, el receptor, la caja actual, un **SLURM Job Array** (`run_vina_hpc.sh`) "
                        "y `run_vina.py --summarize` para obtener `ranking_vina.csv`."
                    )

                    bv1, bv2, bv3 = st.columns(3)
                    with bv1:
                        exh_batch = st.number_input(
                            "Exhaustiveness (Batch):",
                            min_value=4, max_value=64, value=16, step=4,
                            key=f"batch_exh_{pdb_name}"
                        )
                    with bv2:
                        max_jobs = st.number_input(
                            "Tareas simultáneas máx. (%N):",
                            min_value=1, max_value=200, value=min(len(ok_multi_ligs), 10), step=5,
                            key=f"batch_conc_{pdb_name}",
                            help="Limita cuántas tareas del Job Array corren a la vez en la cola."
                        )
                    with bv3:
                        part_batch = st.text_input(
                            "Partición SLURM (opcional):",
                            value="",
                            placeholder="ej. standard",
                            key=f"batch_part_{pdb_name}"
                        ).strip()

                    if not rec_pdbqt3:
                        st.warning(
                            "⚠️ Aún no has preparado el receptor en esta sesión: el paquete incluirá los "
                            "ligandos y scripts, pero pulsa «Preparar receptor» arriba para incluir también "
                            f"`{pdb_name}_receptor.pdbqt` en el ZIP."
                        )

                    batch_files = build_batch_vina_package(
                        pdb_name=pdb_name,
                        ok_ligands=ok_multi_ligs,
                        receptor_pdbqt=rec_pdbqt3,
                        box_center=(cx, cy, cz),
                        box_size=(sx, sy, sz),
                        partition=part_batch,
                        exhaustiveness=exh_batch,
                        num_modes=9,
                        max_concurrent=max_jobs,
                    )

                    st.download_button(
                        label=f"📦 Descargar Paquete Cribado Masivo HPC / PC local ({len(ok_multi_ligs)} ligandos + Job Array .zip)",
                        data=zip_bytes(batch_files),
                        file_name=f"{pdb_name}_batch_vina_{len(ok_multi_ligs)}ligs.zip",
                        mime="application/zip",
                        type="primary",
                        width='stretch',
                        key=f"dl_batch_vina_{pdb_name}_{len(ok_multi_ligs)}"
                    )
                    
                    batch_ipynb_name = f"{pdb_name}_Screening_Vina_Colab.ipynb"
                    with st.expander("📖 Contenido del paquete de cribado y cómo ejecutarlo (Google Colab / PC local / SLURM)"):
                        st.markdown(
                            f"**Archivos incluidos en el `.zip`:**\n"
                            f"* `{pdb_name}_receptor.pdbqt` (receptor preparado)\n"
                            f"* `ligands/*.pdbqt` ({len(ok_multi_ligs)} ligandos) y `ligands_list.txt`\n"
                            f"* `vina_config.txt` (coordenadas de la caja y parámetros)\n"
                            f"* `{batch_ipynb_name}` (cuaderno listo para **Google Colab**)\n"
                            f"* `run_vina.py` (ejecución en **PC local** y resumen de resultados)\n"
                            f"* `run_vina_hpc.sh` (**Job Array SLURM** para clúster HPC)\n\n"
                            f"#### 1. Ejecución en Google Colab (sin instalar Vina ni usar HPC)\n"
                            f"Extrae `{batch_ipynb_name}` y súbelo a [Google Colab](https://colab.research.google.com/). "
                            f"Sube también el `.zip` completo al panel lateral de archivos de Colab y pulsa **Ejecutar todas** (`Ctrl+F9`). "
                            f"Al terminar se descargará `{pdb_name}_screening_results.zip` con `ranking_vina.csv` y todos los `_out.pdbqt`.\n\n"
                            f"#### 2. Ejecución en PC local (Windows / Linux / macOS)\n"
                            f"Descomprime el ZIP y ejecuta en esa carpeta (si estás en Windows, asegúrate de tener `vina` en el PATH o coloca `vina_1.2.7_win.exe` dentro de la misma carpeta):\n"
                            f"```bash\n"
                            f"python run_vina.py\n"
                            f"```\n\n"
                            f"#### 3. Ejecución en clúster HPC (SLURM Job Array)\n"
                            f"Sube los archivos descomprimidos al clúster y envía el array de tareas:\n"
                            f"```bash\n"
                            f"mkdir -p logs results\n"
                            f"sbatch run_vina_hpc.sh\n"
                            f"```"
                        )                    

                else:
                    st.markdown("##### ⚙️ Modo de cálculo y generación de paquete (PC local + SLURM)")

                    calc_mode_label = st.radio(
                        "Tipo de cálculo con AutoDock Vina:",
                        [
                            "Docking completo (búsqueda conformacional global)",
                            "Re-puntuación local / Minimización (--score_only + --local_only)"
                        ],
                        horizontal=True,
                        key=f"vina_calc_mode_{pdb_name}"
                    )
                    is_local_mode = calc_mode_label.startswith("Re-puntuación")

                    if is_local_mode:
                        st.info(
                            "💡 **Modo Re-puntuación / Minimización local:** Ideal para complejos predichos por **Boltz-2 / AlphaFold 3** "
                            "o poses cristalográficas. Evalúa la energía física (ΔG) de la pose exacta (`--score_only`) "
                            "y relaja localmente pequeños choques estéricos (`--local_only`) sin sacar el ligando del bolsillo."
                        )
                        if st.session_state.get("lig_source", "").startswith(("Archivo", "SMILES")):
                            st.warning(
                                "⚠️ Has cargado un ligando externo desde archivo/SMILES: asegúrate de que conserve "
                                "las coordenadas 3D dentro del bolsillo (p. ej. un `.sdf`/`.pdb` extraído de Boltz-2), "
                                "ya que `--local_only` no busca el sitio activo desde cero."
                            )

                    # Recuperar ligando .pdbqt preparado si existe en sesión
                    lig_pdbqt3 = None
                    if st.session_state.get("lig_source", "").startswith("Ligando cristalográfico"):
                        l_s = st.session_state.get("lig_prep")
                        if l_s:
                            lig_pdbqt3 = l_s[1]["pdbqt"]
                    elif ok_multi_ligs:
                        lig_pdbqt3 = ok_multi_ligs[0]["pdbqt"]

                    c_opt1, c_opt2 = st.columns([1, 1], vertical_alignment="bottom")
                    with c_opt1:
                        hpc_partition_vina = st.text_input(
                            "Partición SLURM (opcional):",
                            value="",
                            placeholder="ej. standard",
                            key=f"vina_part_{pdb_name}",
                            help="Déjalo en blanco para usar la cola por defecto del clúster."
                        ).strip()
                    with c_opt2:
                        if not is_local_mode:
                            exh_single = st.number_input(
                                "Exhaustiveness:",
                                min_value=4, max_value=64, value=8, step=4,
                                key=f"single_exh_{pdb_name}"
                            )
                        else:
                            exh_single = 8

                    single_files, cfg_preview, sh_name = build_single_vina_package(
                        pdb_name=pdb_name,
                        dock_name=dock_name,
                        box_center=(cx, cy, cz),
                        box_size=(sx, sy, sz),
                        mode="local" if is_local_mode else "full",
                        receptor_pdbqt=rec_pdbqt3,
                        ligand_pdbqt=lig_pdbqt3,
                        partition=hpc_partition_vina,
                        exhaustiveness=exh_single,
                        num_modes=9,
                    )

                    st.code(cfg_preview, language="ini")

                    missing_items = []
                    if not rec_pdbqt3:
                        missing_items.append(f"`{pdb_name}_receptor.pdbqt` (pulsa «Preparar receptor»)")
                    if not lig_pdbqt3:
                        missing_items.append(f"`{dock_name}.pdbqt` (pulsa «Preparar ligando»)")
                    if missing_items:
                        st.warning(
                            "⚠️ Aún no has preparado: " + " y ".join(missing_items) + ". "
                            "El ZIP incluirá los scripts y la configuración, pero prepáralos arriba si quieres que vayan ya empaquetados."
                        )

                    pkg_tag = "rescore" if is_local_mode else "vina"
                    btn_label = (
                        f"📦 Descargar Paquete Re-puntuación Local ({pdb_name}_{dock_name}_{pkg_tag}.zip)"
                        if is_local_mode else
                        f"📦 Descargar Paquete Docking Vina ({pdb_name}_{dock_name}_{pkg_tag}.zip)"
                    )

                    st.download_button(
                        label=btn_label,
                        data=zip_bytes(single_files),
                        file_name=f"{pdb_name}_{dock_name}_{pkg_tag}.zip",
                        mime="application/zip",
                        type="primary",
                        width='stretch',
                        key=f"dl_single_pkg_{pdb_name}_{dock_name}_{pkg_tag}"
                    )

                    ipynb_name = f"{pdb_name}_{dock_name}_Vina_Colab.ipynb"
                    with st.expander("📖 Contenido del ZIP y cómo ejecutarlo (Google Colab / PC local / SLURM)"):
                        included_list = "\n".join(f"* `{fn}`" for fn in single_files.keys())
                        st.markdown(
                            f"**Archivos incluidos en el `.zip`:**\n{included_list}\n\n"
                            f"#### 1. Ejecución en Google Colab (sin instalar Vina)\n"
                            f"Extrae `{ipynb_name}` y súbelo a [Google Colab](https://colab.research.google.com/). "
                            f"Sube también el archivo `.zip` completo al panel de archivos de Colab y pulsa **Ejecutar todas**.\n\n"
                            f"#### 2. Ejecución en PC local\n"
                            f"Descomprime el ZIP y ejecuta en esa carpeta (si estás en Windows, asegúrate de tener `vina` en el PATH o coloca `vina_1.2.7_win.exe` dentro de la misma carpeta):\n"
                            f"```bash\n"
                            f"python run_vina.py\n"
                            f"```\n\n"
                            f"#### 3. Ejecución en clúster HPC (SLURM)\n"
                            f"Sube los archivos descomprimidos al clúster y envía el trabajo a la cola:\n"
                            f"```bash\n"
                            f"sbatch {sh_name}\n"
                            f"```"
                        )
            else:
                st.warning("⚠️ No se encontraron coordenadas atómicas válidas para calcular la caja de docking.")
            
with tab4:
    st.markdown("### 📈 Análisis de resultados de docking")
    st.caption("Carga las poses (Vina `.pdbqt`, SDF o PDB multimodelo) y analiza sus interacciones "
               "con el receptor: visor 3D, mapa 2D y resumen de todas las poses.")
    if not (HAS_OB and HAS_RDKIT):
        st.error("Esta pestaña necesita Open Babel y RDKit: `pip install openbabel-wheel rdkit` "
                 "(y `meeko gemmi` para leer bien los PDBQT de Vina).")
    else:
        rec_choices = []
        if result is not None:
            rec_choices.append("Proteína limpia del visor")
        prepared_rec = st.session_state.get("rec_prep")
        if prepared_rec:
            rec_choices.append("Receptor protonado preparado (con H)")
        rec_choices.append("Subir otro PDB")
        rec_src = st.radio("Receptor:", rec_choices, horizontal=True, key="res_rec_src")
        protein_pdb = None
        if rec_src == "Subir otro PDB":
            up_rec = st.file_uploader("Receptor (.pdb)", type=["pdb"], key="res_rec_file")
            if up_rec is not None:
                protein_pdb = up_rec.getvalue().decode("utf-8", errors="ignore")
        elif rec_src.startswith("Receptor protonado"):
            protein_pdb = prepared_rec[1]["pdb"]
        else:
            protein_pdb = result["cleaned"]
        st.caption("El receptor debe estar en el mismo sistema de coordenadas que usaste en el docking.")

        pose_name, pose_text, smi_tpl = None, "", ""
        c_up, c_paste = st.columns(2)
        with c_up:
            up_pose = st.file_uploader("Resultado del docking:", type=["pdbqt", "sdf", "pdb"],
                                       key="res_pose_file")
        with c_paste:
            pasted = st.text_area("…o pega aquí el contenido", height=130, key="res_pose_paste")
        smi_tpl = st.text_input("SMILES del ligando (opcional; restaura enlaces si el archivo no los trae)",
                                key="res_smiles")
        if up_pose is not None:
            pose_name, pose_text = up_pose.name, up_pose.getvalue().decode("utf-8", errors="ignore")
        elif pasted.strip():
            pose_name, pose_text = "pegado", pasted
        if protein_pdb and pose_text:
            try:
                poses, pose_method, pose_warn = load_poses(pose_name, pose_text, smi_tpl.strip())
            except Exception as e:
                poses, pose_method, pose_warn = [], "", []
                st.error(f"No se pudo leer el archivo de poses: {e}")

            if poses:
                st.caption(f"{len(poses)} poses · lectura con: {pose_method}")
                for w in pose_warn:
                    st.warning(w)
                ref_opts4 = ["Ninguno"] + (lig_options if has_pdb else [])
                ref_choice = st.selectbox("Ligando cristalográfico de referencia (superponer y calcular RMSD):",
                                          ref_opts4, key="res_ref_lig")
                rmsds, rm_note, ref_lig_pdb = [None] * len(poses), "", ""
                if ref_choice != "Ninguno":
                    rr, rrest = ref_choice.split(" ", 1)
                    rn_, rc_ = rrest.split(":")
                    ref_lig_pdb = extract_single_ligand(raw_pdb, rr, int(rn_), rc_)
                    ref_mol_res = ligand_mol_for_map(ref_lig_pdb, ensure_smiles(pdb_name, ref_choice, rr))
                    if ref_mol_res is not None:
                        for k_, p_ in enumerate(poses):
                            try:
                                rmsds[k_], rm_note = ligand_rmsd(pose_mol(p_["molblock"]), ref_mol_res)
                            except Exception as e:
                                rm_note = str(e)[:80]
                rows5 = pose_rows(poses, rmsds if ref_choice != "Ninguno" else None)
                st.dataframe(rows5, hide_index=True, width='stretch')
                st.caption("**RMSD l.b. / u.b. (vs pose 1)**: distancia entre cada pose y la mejor pose del archivo "
                           "(no frente al cristal): u.b. empareja cada átomo con su homólogo; l.b. con el átomo más "
                           "cercano del mismo elemento (l.b. ≤ u.b.). **Ki estimada** = exp(ΔG/RT), T = 298,15 K "
                           "(orientativa). **Nº conf. en clúster / Runs totales**: solo en resultados generados "
                           "con el modo «Runs independientes».")
                if ref_choice != "Ninguno":
                    vals_ok = [(k, v) for k, v in enumerate(rmsds) if v is not None]
                    if vals_ok:
                        top = rmsds[0]
                        bk, bv_ = min(vals_ok, key=lambda t: t[1])
                        if top is not None:
                            verdict = ("✅ redocking exitoso" if top <= 2.0 else
                                       "⚠️ la pose de mejor afinidad no reproduce la experimental")
                            st.success(f"Pose 1 (mejor afinidad): RMSD = {top:.2f} Å — {verdict}. "
                                       f"Mejor RMSD entre todas: {bv_:.2f} Å (pose {bk + 1}). "
                                       f"Método: {rm_note}.")
                        else:
                            st.info(f"Mejor RMSD entre todas: {bv_:.2f} Å (pose {bk + 1}). "
                                    f"Método: {rm_note}.")
                    else:
                        st.warning(f"No se pudo calcular el RMSD: {rm_note or 'sin correspondencia entre átomos'}. "
                                   "Comprueba que la referencia sea el mismo ligando y que el receptor "
                                   "esté en el mismo sistema de coordenadas.")

                def _pose_label(k):
                    sc = poses[k]["score"]
                    return f"Pose {k + 1}" + (f" · {sc:.2f} kcal/mol" if sc is not None else "")

                r1, r2 = st.columns([2, 1])
                with r1:
                    pose_idx = st.selectbox("Pose a analizar:", list(range(len(poses))),
                                            format_func=_pose_label, key="res_pose_idx")
                with r2:
                    res_labels = st.checkbox("Etiquetas de residuos", value=True, key="res_labels")

                pmol = pose_mol(poses[pose_idx]["molblock"])
                cpx, _key = build_pose_complex(protein_pdb, pmol)
                with st.spinner("Analizando interacciones..."):
                    p_items, p_method, p_warn = analyze_complex(cpx, "LIG", 1, "Z")
                if p_warn:
                    st.warning(p_warn)

                p_found = sorted({it["tipo"] for it in p_items})
                p_chosen = st.multiselect("Tipos de interacción:", p_found, default=p_found,
                                          key=f"res_types_{pose_idx}_{len(p_items)}")
                p_filtered = [it for it in p_items if it["tipo"] in p_chosen]
                st.caption(f"Método: {p_method} · " +
                           " ".join(f"{INTER_EMOJI.get(t, '▫️')} {t}" for t in p_chosen)
                           + "  · 🟣 pose" + ("  · 🟢 cristalográfico" if ref_choice != "Ninguno" else ""))

                pv = build_pose_view(protein_pdb, pmol, p_filtered, res_labels, ref_lig_pdb, cofactors=retained_tuple)
                showmol(pv, height=560, width=700)

                if p_filtered:
                    st.dataframe([{"Tipo": it["tipo"], "Residuo": f"{it['resname']}{it['resnum']}",
                                   "Cadena": it["chain"], "Distancia (Å)": it["dist"]}
                                  for it in sorted(p_filtered,
                                                   key=lambda t: (t["chain"], t["resnum"], t["tipo"]))],
                                 width='stretch', hide_index=True)
                elif not p_items:
                    st.info("No se detectaron interacciones para esta pose.")

                with st.expander("🗺️ Mapa 2D de interacciones", expanded=False):
                    dark_p = st.checkbox("Fondo oscuro", value=True, key="res_map_dark")
                    if p_filtered:
                        try:
                            svg_p = interaction_map_svg(pmol, p_filtered, title=_pose_label(pose_idx),
                                                        dark=dark_p)
                            st.markdown(svg_img_html(svg_p), unsafe_allow_html=True)
                            st.download_button("📥 Mapa 2D (.svg)", svg_p.encode("utf-8"),
                                               file_name=f"pose_{pose_idx + 1}_mapa2D.svg",
                                               mime="image/svg+xml", key="res_dl_svg")
                        except Exception as e:
                            st.warning(f"No se pudo generar el mapa 2D: {e}")
                    else:
                        st.caption("No hay interacciones que dibujar.")

                d1, d2 = st.columns(2)
                with d1:
                    st.download_button("📥 Pose (.sdf)", (Chem.MolToMolBlock(pmol) + "$$$$\n").encode(),
                                       file_name=f"pose_{pose_idx + 1}.sdf", width='stretch',
                                       key="res_dl_sdf")
                with d2:
                    st.download_button("📥 Complejo receptor + pose (.pdb)", cpx.encode(),
                                       file_name=f"complejo_pose_{pose_idx + 1}.pdb",
                                       width='stretch', key="res_dl_cpx")

                with st.expander("📤 Exportar imagen PNG / ChimeraX / PyMOL", expanded=False):
                    exp_tool4 = st.radio(
                        "Formato de exportación:",
                        ["Imagen PNG (alta resolución)", "ChimeraX (.cxc)", "PyMOL (.pse / .pml)"],
                        horizontal=True,
                        key=f"exp_tool_t4_{pose_idx}"
                    )

                    if exp_tool4 == "Imagen PNG (alta resolución)":
                        bg_opt4 = st.radio(
                            "Fondo de la imagen:",
                            ["Transparente", "Blanco", "Negro"],
                            horizontal=True,
                            key=f"bg_png_t4_{pose_idx}"
                        )
                        render_3d_png_capture_button(
                            filename=f"pose_{pose_idx + 1}_{bg_opt4.lower()}.png",
                            key_suffix=f"t4_{pose_idx}",
                        )

                    elif exp_tool4 == "ChimeraX (.cxc)":
                        cxc_txt4 = build_chimerax_cxc(p_filtered, "/Z:1")
                        cx_zip4 = zip_files({
                            "complejo.pdb": cpx,
                            "interacciones.cxc": cxc_txt4,
                            "LEEME.txt": "Abre ChimeraX en esta carpeta y ejecuta: open interacciones.cxc\n"
                        })
                        st.download_button(
                            "📥 Descargar paquete ChimeraX (.zip)",
                            cx_zip4,
                            file_name=f"pose_{pose_idx + 1}_chimerax.zip",
                            mime="application/zip",
                            type="primary",
                            width='stretch',
                            key=f"dl_cx_t4_{pose_idx}"
                        )

                    else:
                        pm_custom5 = pymol_ui("t5")
                        pse5 = f"res_pse_{pose_idx}_{hashlib.md5(cpx.encode()).hexdigest()[:8]}"
                        if st.button("🧩 Generar sesión de PyMOL (.pse) de esta pose", key=f"btn_{pse5}"):
                            with st.spinner("Generando la sesión con PLIP + PyMOL..."):
                                st.session_state[pse5] = export_pymol_session(
                                    cpx, "LIG:Z:1", p_items, "resn LIG and chain Z and resi 1", pymol_exe=pm_custom5)
                        if pse5 in st.session_state:
                            pse_d, pse_n, pse_ds = st.session_state[pse5]
                            st.download_button(f"📥 Descargar {pse_n}", pse_d, file_name=f"pose_{pose_idx + 1}_{pse_n}",
                                               mime="application/octet-stream", type="primary", key=f"dl_{pse5}")
                            st.caption(pse_ds)

                # ---- resumen de todas las poses ----
                with st.expander("📋 Resumen de todas las poses"):
                    n_max = len(poses)
                    n_an = st.slider("Poses a analizar", 1, n_max, min(n_max, 9),
                                     key="res_n_an") if n_max > 1 else 1
                    sum_sig = (hashlib.md5(pose_text.encode()).hexdigest(),
                               hashlib.md5(protein_pdb.encode()).hexdigest(), n_an)
                    if st.button("Analizar poses", key="res_btn_all"):
                        per_pose, rows = [], []
                        bar = st.progress(0.0, text="Analizando poses...")
                        for k in range(n_an):
                            m_k = pose_mol(poses[k]["molblock"])
                            c_k, _ = build_pose_complex(protein_pdb, m_k)
                            it_k, meth_k, _w = analyze_complex(c_k, "LIG", 1, "Z")
                            lab = f"Pose {k + 1}"
                            per_pose.append((lab, it_k))
                            cnt = Counter_types(it_k)
                            row_s = {"Pose": k + 1, "Afinidad (kcal/mol)": poses[k]["score"],
                                     "Ki estimada": format_ki(poses[k]["score"]),
                                     "Nº interacciones": len(it_k), **cnt}
                            if ref_choice != "Ninguno" and rmsds[k] is not None:
                                row_s["RMSD vs cristal (Å)"] = round(rmsds[k], 2)
                            rows.append(row_s)
                            bar.progress((k + 1) / n_an, text=f"Pose {k + 1}/{n_an}")
                        bar.empty()
                        st.session_state["res_summary"] = (sum_sig, per_pose, rows)
                    stored_sum = st.session_state.get("res_summary")
                    if stored_sum and stored_sum[0] == sum_sig:
                        _, per_pose, rows = stored_sum
                        st.markdown("**Interacciones por pose**")
                        st.dataframe(rows, hide_index=True, width='stretch')
                        matrix = interaction_matrix(per_pose)
                        if matrix:
                            st.markdown("**Residuos × poses** (HB puente H · HP hidrofóbico · SB puente salino · "
                                        "πS apilamiento π · πC π–catión · HX halógeno · WB agua · MC metal; "
                                        "`~` = aproximado)")
                            st.dataframe(matrix, hide_index=True, width='stretch')
                            st.bar_chart({f"{r['Residuo']}:{r['Cadena']}": r["Nº poses"] for r in matrix[:15]})
                        else:
                            st.info("No se detectaron interacciones en las poses analizadas.")
                    elif stored_sum:
                        st.caption("Los ajustes han cambiado: pulsa de nuevo «Analizar poses».")
            else:
                st.warning("No se encontraron poses en el archivo.")
        else:
            st.info("Sube el archivo de resultados (por ejemplo `out.pdbqt` de Vina) o pega su contenido.")

with tab5:
    st.markdown("### 🧬 Entrada para GROMACS (dinámica molecular)")
    st.caption("Genera un paquete listo para simular: proteína con los H a pH (PDB2PQR/PROPKA), ligando "
               "parametrizado (GAFF2 + cargas AM1-BCC con acpype), archivos .mdp y un script reanudable "
               "con todo el flujo (pdb2gmx → caja → agua → iones → minimización → NVT → NPT → producción).")

    if not (HAS_OB and HAS_RDKIT):
        st.error("Esta pestaña necesita Open Babel y RDKit: `pip install openbabel-wheel rdkit`.")
    else:
        cry6 = st.session_state.get("lig_prep")
        ext6 = st.session_state.get("ext_prep")
        kinds = ["Complejo con pose externa / resultados del docking"]
        if cry6:
            kinds.append("Complejo con el ligando cristalográfico preparado")
        kinds.append("Solo proteína (apo)")

        kind = st.radio("Sistema a simular:", kinds,
                        key="gm_kind_" + hashlib.md5("|".join(kinds).encode()).hexdigest()[:6])

        mol6, lig_desc = None, ""
        if kind.startswith("Complejo con pose externa"):
            up_pose6 = st.file_uploader(
                "Sube la pose del ligando (.pdbqt, .sdf, .mol2, .pdb):",
                type=["pdbqt", "sdf", "mol2", "pdb"],
                key="gm_ext_pose_file"
            )
            smi_tpl6 = st.text_input(
                "SMILES del ligando (opcional; restaura órdenes de enlace si subes un .pdbqt o .pdb):",
                key="gm_ext_smiles"
            )
            if up_pose6 is not None:
                p_txt6 = up_pose6.getvalue().decode("utf-8", errors="ignore")
                poses6, _, _ = load_poses(up_pose6.name, p_txt6, smi_tpl6.strip())
                if poses6:
                    k6 = st.selectbox(
                        "Pose:", list(range(len(poses6))), key="gm_pose",
                        format_func=lambda k: f"Pose {k + 1}" + (
                            f" · {poses6[k]['score']:.2f} kcal/mol" if poses6[k]["score"] is not None else "")
                    )
                    pose_rdmol = pose_mol(poses6[k6]["molblock"])
                    base_nm6 = safe_name(up_pose6.name.rsplit(".", 1)[0])
                    lig_desc = f"{base_nm6}_pose{k6 + 1}"

                    # Recuperar el SDF original preparado en la pestaña 3 (con H a pH y órdenes de enlace correctos)
                    orig_sdf = None
                    if cry6 and cry6[1]["name"] in base_nm6:
                        orig_sdf = cry6[1]["sdf"]
                    elif ext6:
                        for item in ext6[1]:
                            if item.get("ok") and item["name"] in base_nm6:
                                orig_sdf = item["sdf"]
                                break

                    if orig_sdf:
                        tpl_mol = Chem.MolFromMolBlock(orig_sdf, removeHs=False)
                        heavy_tpl = Chem.RemoveHs(tpl_mol)
                        heavy_pose = Chem.RemoveHs(pose_rdmol)
                        match = heavy_tpl.GetSubstructMatch(heavy_pose)
                        if match:
                            conf_tpl = heavy_tpl.GetConformer()
                            conf_pose = heavy_pose.GetConformer()
                            for idx_pose, idx_tpl in enumerate(match):
                                conf_tpl.SetAtomPosition(idx_tpl, conf_pose.GetAtomPosition(idx_pose))
                            Chem.SanitizeMol(heavy_tpl)
                            mol6 = Chem.AddHs(heavy_tpl, addCoords=True)
                        else:
                            mol6 = pose_rdmol
                    else:
                        mol6 = pose_rdmol
                else:
                    st.warning("No se encontraron poses válidas en el archivo subido.")

        elif kind.startswith("Complejo con el ligando cristalográfico"):
            mol6 = Chem.MolFromMolBlock(cry6[1]["sdf"], removeHs=False)
            lig_desc = f"{cry6[1]['name']} (cristalográfico)"

        has_lig6 = mol6 is not None
        if has_lig6 and not any(a.GetAtomicNum() == 1 for a in mol6.GetAtoms()):
            mol6 = Chem.AddHs(mol6, addCoords=True)
            st.warning("El ligando no traía hidrógenos: se añadieron sin considerar el pH. Revisa su estado de "
                       "protonación (el PDBQT de Vina no incluye los H apolares).")

        prepared_rec6 = st.session_state.get("rec_prep")
        rec_opts6 = []
        if prepared_rec6:
            rec_opts6.append("Receptor protonado preparado (PDB2PQR/PROPKA)")
        if result is not None:
            rec_opts6.append("Proteína limpia del visor")
        rec_opts6.append("Subir archivo .pdb del receptor")
        
        prot_choice = st.radio(
            "Proteína:",
            rec_opts6,
            horizontal=True,
            key="gm_prot_" + hashlib.md5("|".join(rec_opts6).encode()).hexdigest()[:6]
        )
        protein_text6 = None
        
        if prot_choice.startswith("Receptor protonado"):
            protein_text6 = prepared_rec6[1]["pdb"]
        elif prot_choice.startswith("Proteína limpia"):
            protein_text6 = result["cleaned"]
            st.info("Prepara el receptor en la pestaña 🧪 (mejor con PDB2PQR + PROPKA) para conservar los estados "
                    "de protonación de His, Asp y Glu. Sin él, `pdb2gmx` añadirá los H con sus valores por defecto.")
        else:
            up_prot6 = st.file_uploader("Sube el receptor (.pdb):", type=["pdb"], key="gm_up_prot")
            if up_prot6 is not None:
                protein_text6 = up_prot6.getvalue().decode("utf-8", errors="ignore")
                if not has_pdb:
                    pdb_name = safe_name(up_prot6.name.rsplit(".", 1)[0])
                st.caption("💡 Asegúrate de que el archivo `.pdb` subido ya contenga los hidrógenos y estados de protonación deseados (p. ej. `protein_amber.pdb`).")
                
        # --- Cofactores / iones retenidos desde la pestaña 1 para .itp y script HPC ---
        retained_cofactors = list(st.session_state.get("retained_cofactors", []))
        short_to_raw = st.session_state.get("resname_short_to_raw", {})
        extracted_cofactor_pdbs: dict[str, str] = st.session_state.get("retained_cofactor_pdbs", {})
        
        ion_specs: list[IonCofactorSpec] = []
        organic_specs: list[OrganicCofactorSpec] = []
        cofactor_pdb_files: dict[str, str] = {}
        hpc_script: str | None = None
        
        if retained_cofactors:
            st.markdown("#### Cofactores / iones retenidos (parametrización .itp / HPC)")
            st.caption(
                "Los residuos excluidos automáticamente por `pdb2gmx` con AMBER requieren `.itp` propio "
                "(puedes generar `.itp` directos para iones o exportar el script para ACPYPE/AmberTools en el clúster)."
            )
        
            for code in retained_cofactors:
                orig_label = short_to_raw.get(code, code)
                title = f"Residuo retenido: {code}" + (f" (origen: {orig_label})" if orig_label != code else "")
                with st.expander(title, expanded=False):
                    kind_cof = st.selectbox(
                        "Clasificación",
                        ["Cofactor / ligando orgánico (HPC / ACPYPE)", "Ion monoatómico (.itp directo)"],
                        key=f"gm_cof_kind_{code}",
                    )
                    count_cof = st.number_input(
                        "Número de copias",
                        min_value=1,
                        step=1,
                        value=1,
                        key=f"gm_cof_cnt_{code}",
                    )
        
                    if kind_cof.startswith("Ion"):
                        c1, c2, c3 = st.columns(3)
                        atom_nm = c1.text_input("Nombre de átomo", value=code[:2], key=f"gm_ion_at_{code}")
                        z_val = c2.number_input(
                            "Z (núm. atómico)",
                            min_value=1,
                            max_value=118,
                            value=57 if "L" in code else 12,
                            key=f"gm_ion_z_{code}",
                        )
                        mass_val = c3.number_input(
                            "Masa (u)",
                            min_value=1.0,
                            value=138.905 if z_val == 57 else 24.305,
                            format="%.4f",
                            key=f"gm_ion_m_{code}",
                        )
        
                        c4, c5, c6 = st.columns(3)
                        q_ion = c4.number_input(
                            "Carga formal",
                            value=3.0 if z_val == 57 else 2.0,
                            step=0.5,
                            format="%.2f",
                            key=f"gm_ion_q_{code}",
                        )
                        sig_ion = c5.number_input(
                            "Sigma (nm)",
                            min_value=0.01,
                            value=0.314,
                            step=0.005,
                            format="%.4f",
                            key=f"gm_ion_sig_{code}",
                        )
                        eps_ion = c6.number_input(
                            "Epsilon (kJ/mol)",
                            min_value=0.0001,
                            value=0.05,
                            step=0.01,
                            format="%.4f",
                            key=f"gm_ion_eps_{code}",
                        )
        
                        ion_spec = IonCofactorSpec(
                            resname=code,
                            atom_name=atom_nm,
                            atomic_number=int(z_val),
                            mass=float(mass_val),
                            charge=float(q_ion),
                            sigma_nm=float(sig_ion),
                            epsilon_kj_mol=float(eps_ion),
                            count=int(count_cof),
                        )
                        ion_specs.append(ion_spec)
                        st.download_button(
                            label=f"⬇️ Descargar {ion_spec.resolved_itp_filename()}",
                            data=build_ion_itp(ion_spec),
                            file_name=ion_spec.resolved_itp_filename(),
                            mime="text/plain",
                            key=f"gm_dl_ion_{code}",
                        )
                    else:
                        c1, c2 = st.columns(2)
                        pdb_cof = c1.text_input(
                            "Archivo PDB limpio de entrada",
                            value=f"{code}_H.pdb",
                            key=f"gm_org_pdb_{code}",
                        )
                        q_org = c2.number_input("Carga neta formal", value=0, step=1, key=f"gm_org_q_{code}")
        
                        pdb_target_name = (pdb_cof or "").strip() or f"{code}_H.pdb"
                        if code in extracted_cofactor_pdbs and extracted_cofactor_pdbs[code]:
                            cofactor_pdb_files[pdb_target_name] = extracted_cofactor_pdbs[code]
                            st.caption(
                                f"PDB extraído de la pestaña 1 listo para incluirse como `{pdb_target_name}` en el ZIP."
                            )
                        else:
                            st.caption(
                                f"No se encontró PDB extraído en la pestaña 1 para `{code}`; "
                                f"deberás aportar `{pdb_target_name}` en el HPC."
                            )
        
                        organic_specs.append(
                            OrganicCofactorSpec(
                                mol_name=code,
                                pdb_filename=pdb_target_name,
                                net_charge=int(q_org),
                                count=int(count_cof),
                            )
                        )
        
            if organic_specs or ion_specs:
                chg_default = (st.session_state.get("gm_hpc_chg") or "bcc").strip() or "bcc"
                at_default = (st.session_state.get("gm_hpc_at") or "gaff2").strip() or "gaff2"
                env_default = st.session_state.get("gm_hpc_env", "# module load gromacs ambertools acpype")
        
                with st.expander("🖥️ Script para parametrizar en el superordenador (ACPYPE / AmberTools)", expanded=False):
                    hpc_c1, hpc_c2 = st.columns(2)
                    chg_method = hpc_c1.text_input("Método de carga (acpype -c / antechamber -c)", value=chg_default, key="gm_hpc_chg")
                    at_type = hpc_c2.text_input("Tipo de átomo (acpype -a / antechamber -at)", value=at_default, key="gm_hpc_at")
                    hpc_env_cmd = st.text_area(
                        "Comandos de entorno / módulos en el HPC:",
                        value=env_default,
                        height=68,
                        key="gm_hpc_env",
                    )
                    hpc_script = build_hpc_cofactors_script(
                        organic_cofactors=organic_specs,
                        ions=ion_specs,
                        charge_method=(chg_method or "bcc").strip() or "bcc",
                        atom_type=(at_type or "gaff2").strip() or "gaff2",
                        hpc_setup_cmd=hpc_env_cmd,
                    )
                    st.download_button(
                        label="⬇️ Descargar prepare_cofactors_hpc.sh",
                        data=hpc_script,
                        file_name="prepare_cofactors_hpc.sh",
                        mime="text/x-sh",
                        key="gm_dl_hpc_sh",
                    )
        
                # Fallback si el expander está cerrado: usa los valores actuales en session_state
                if hpc_script is None:
                    hpc_script = build_hpc_cofactors_script(
                        organic_cofactors=organic_specs,
                        ions=ion_specs,
                        charge_method=(st.session_state.get("gm_hpc_chg") or chg_default).strip() or "bcc",
                        atom_type=(st.session_state.get("gm_hpc_at") or at_default).strip() or "gaff2",
                        hpc_setup_cmd=st.session_state.get("gm_hpc_env", env_default),
                    )
        
        st.markdown("#### Parámetros")
        pa, pb, pc = st.columns(3)
        with pa:
            ff6 = st.selectbox("Campo de fuerzas (proteína)", GMX_AMBER_FFS, key="gm_ff",
                               help="Familia AMBER: es la compatible con GAFF/GAFF2 para el ligando.")
        with pb:
            water6 = st.selectbox("Modelo de agua", list(GMX_WATERS), key="gm_water")
        with pc:
            box6 = st.selectbox("Caja", ["dodecahedron", "cubic"], key="gm_box",
                                format_func=lambda b: "Dodecaedro rómbico (menos agua)" if b == "dodecahedron" else "Cúbica")
        pd_, pe, pf = st.columns(3)
        with pd_:
            dist6 = st.number_input("Distancia soluto–borde (nm)", 0.8, 3.0, 1.0, 0.1, key="gm_dist")
        with pe:
            conc6 = st.number_input("NaCl (M)", 0.0, 1.0, 0.15, 0.05, key="gm_conc")
        with pf:
            temp6 = st.number_input("Temperatura (K)", 250.0, 400.0, 300.0, 1.0, key="gm_temp")
        pg_, ph_, pi_ = st.columns(3)
        with pg_:
            pres6 = st.number_input("Presión (bar)", 0.5, 10.0, 1.0, 0.5, key="gm_pres")
        with ph_:
            dt6 = st.selectbox("Paso de integración (fs)", [2, 1, 4], key="gm_dt",
                               help="2 fs con restricciones h-bonds es lo estándar. 4 fs exige masas de H aumentadas.")
        with pi_:
            em6 = st.number_input("Pasos de minimización", 10, 100000, 5000, 500, key="gm_em")
        pj, pk, pl = st.columns(3)
        with pj:
            nvt6 = st.number_input("NVT (ps)", 1.0, 5000.0, 100.0, 10.0, key="gm_nvt")
        with pk:
            npt6 = st.number_input("NPT (ps)", 1.0, 5000.0, 100.0, 10.0, key="gm_npt")
        with pl:
            prod6 = st.number_input("Producción (ns)", 0.001, 10000.0, 10.0, 1.0, key="gm_prod")
        pm_, pn_ = st.columns(2)
        with pm_:
            out6 = st.number_input("Guardar trayectoria cada (ps)", 1.0, 1000.0, 10.0, 1.0, key="gm_out")
        with pn_:
          part6 = st.text_input(
              "Partición SLURM (opcional):",
              value="",
              placeholder="ej. gpu",
              key="gm_part",
              help="Déjalo en blanco para usar la partición por defecto de tu clúster."
          ).strip()
        gaff6, charges6 = "gaff2", "bcc"
        if has_lig6:
            with pn_:
                gaff6 = st.selectbox("Campo de fuerzas del ligando", ["gaff2", "gaff"], key="gm_gaff")
            charges6 = st.radio("Cargas del ligando", ["bcc", "gas"], horizontal=True, key="gm_chg",
                                format_func=lambda c: "AM1-BCC (recomendado, más lento)" if c == "bcc"
                                else "Gasteiger (rápido, menos preciso)")

        cof_sig6 = tuple(
            sorted(
                [("ion", i.resname, i.charge, i.sigma_nm, i.epsilon_kj_mol, i.count) for i in ion_specs]
                + [("org", c.mol_name, c.pdb_filename, c.net_charge, c.count) for c in organic_specs]
            )
        )
        p6 = dict(ff=ff6, water=water6, box=box6, dist=float(dist6), conc=float(conc6), temp=float(temp6),
                  pres=float(pres6), dt=dt6 / 1000.0, em_steps=int(em6), nvt_ps=float(nvt6),
                  npt_ps=float(npt6), prod_ns=float(prod6), out_ps=float(out6), gaff=gaff6, charges=charges6,
                  partition=part6)
        prot_hash6 = hashlib.md5(protein_text6.encode()).hexdigest()[:8] if protein_text6 else "no_prot"
        sig6 = (kind, lig_desc, tuple(sorted(p6.items())), prot_hash6, cof_sig6)

        if st.button("📦 Generar paquete GROMACS", type="primary", width='stretch', key="gm_go"):
            if not protein_text6:
                st.warning("Sube o selecciona primero el archivo .pdb del receptor.")
            elif kind.startswith("Complejo") and not has_lig6:
                st.warning("Sube primero el archivo de la pose del ligando.")
            else:
                try:
                    # 1. Filtrar HETATM no soportados por AMBER (evita Fatal error en pdb2gmx)
                    amber_ions = {"NA", "CL", "K", "MG", "ZN", "CA", "FE", "CU", "MN"}
                    clean_prot_lines = []
                    skipped_hets = set()
                    for l in protein_text6.splitlines():
                        if l.startswith(("ATOM", "TER")):
                            clean_prot_lines.append(l)
                        elif l.startswith("HETATM"):
                            rn = l[17:20].strip()
                            if rn in amber_ions:
                                clean_prot_lines.append(l)
                            else:
                                skipped_hets.add(rn)
                    filtered_protein_pdb = "\n".join(clean_prot_lines) + "\n"

                    ligand6, lig_files6, net6 = None, None, 0
                    if has_lig6:
                        mol2_6, sdf6, net6, _nat6 = mol_to_mol2_sdf(mol6)
                        ligand6 = (mol2_6, sdf6, net6)

                    files6, info6 = build_gmx_package(p6, filtered_protein_pdb, ligand6, lig_files6)
                    info6 = dict(info6 or {})
                    info6.setdefault("changes", {})
                    info6.setdefault("n_prot_atoms", 0)
                    info6["skipped_hets"] = sorted(skipped_hets)

                    # 2. Renombrar CYS sin HG a CYX (puentes disulfuro) en protein_amber.pdb
                    if "protein_amber.pdb" in files6:
                        cys_atoms = {}
                        for l in files6["protein_amber.pdb"].splitlines():
                            if l.startswith("ATOM") and l[17:20].strip() == "CYS":
                                cys_atoms.setdefault((l[21], l[22:27]), set()).add(l[12:16].strip())
                        cyx_keys = {k for k, at in cys_atoms.items() if at and "HG" not in at}
                        if cyx_keys:
                            patched_prot = []
                            for l in files6["protein_amber.pdb"].splitlines():
                                if l.startswith("ATOM") and (l[21], l[22:27]) in cyx_keys:
                                    l = l[:17] + "CYX" + l[20:]
                                patched_prot.append(l)
                            files6["protein_amber.pdb"] = "\n".join(patched_prot) + "\n"
                            info6["changes"]["CYX"] = len(cyx_keys)

                    built_msg, build_log, summ6 = None, "", None
                    build_err = None

                    files6["README.md"] = build_gmx_readme(
                        p6, has_lig6, net6, info6["changes"], info6["n_prot_atoms"]
                    )

                    cof_charge_method = st.session_state.get("gm_hpc_chg") or p6.get("charges") or "bcc"
                    cof_atom_type = st.session_state.get("gm_hpc_at") or p6.get("gaff") or "gaff2"
                    
                    if "run_gromacs.sh" in files6:
                        files6["run_gromacs.sh"] = build_gmx_script(
                            p=p6,
                            has_ligand=has_lig6,
                            net_charge=net6,
                            job_name=f"{pdb_name}_gmx",
                            ligands=None,
                            organic_cofactors=organic_specs,
                            ions=ion_specs,
                            cofactors_dir="cofactors_hpc",
                            cof_charge_method=cof_charge_method,
                            cof_atom_type=cof_atom_type,
                        )

                    if (organic_specs or ion_specs) and ("topol.top" in files6 or "run_gromacs.sh" in files6):
                        new_topol, new_run_sh = update_topol_and_run_script(
                            topol_text=files6.get("topol.top", ""),
                            run_script_text=files6.get("run_gromacs.sh", ""),
                            ion_specs=ion_specs,
                            organic_specs=organic_specs,
                            cofactors_dir="cofactors_hpc",
                            charge_method=cof_charge_method,
                            atom_type=cof_atom_type,
                        )
                        if "topol.top" in files6:
                            files6["topol.top"] = new_topol
                        if "run_gromacs.sh" in files6:
                            files6["run_gromacs.sh"] = new_run_sh
                            
                    raw_zip = zip_bytes(files6)
                    if organic_specs or ion_specs or cofactor_pdb_files:
                        script_to_pack = (
                            hpc_script
                            if ("hpc_script" in locals() and hpc_script)
                            else (
                                build_hpc_cofactors_script(
                                    organic_cofactors=organic_specs,
                                    ions=ion_specs,
                                )
                                if (organic_specs or ion_specs)
                                else None
                            )
                        )
                        final_zip = inject_cofactors_into_gmx_zip(
                            base_zip_bytes=raw_zip,
                            ion_specs=ion_specs,
                            organic_specs=organic_specs,
                            hpc_script_text=script_to_pack,
                            cofactor_pdb_files=cofactor_pdb_files,
                            subdir="cofactors_hpc",
                        )
                    else:
                        final_zip = raw_zip
                    
                    with zipfile.ZipFile(io.BytesIO(final_zip), "r") as zf_check:
                        packed_files = sorted(zf_check.namelist())

                    st.session_state["gmx_pkg"] = {
                        "sig": sig6,
                        "zip": final_zip,
                        "files": packed_files,
                        "script": files6.get("run_gromacs.sh", ""),
                        "mdp": {k: v for k, v in files6.items() if k.startswith("mdp/")},
                        "summary": summ6 if built_msg else None,
                        "built_msg": built_msg,
                        "build_err": build_err,
                        "log": build_log,
                        "info": info6,
                        "net": net6,
                        "lig_params": bool(lig_files6),
                    }
                except Exception as e:
                    st.session_state.pop("gmx_pkg", None)
                    st.error(f"No se pudo generar el paquete: {e}")

        pkg = st.session_state.get("gmx_pkg")
        if pkg and pkg["sig"] == sig6:
            name6 = f"{pdb_name}_{safe_name(lig_desc) if has_lig6 else 'apo'}_gromacs"
            if pkg["info"].get("skipped_hets"):
                st.warning(
                    "Se excluyeron cofactores/HETATM no soportados automáticamente por AMBER en `pdb2gmx`: "
                    f"**{', '.join(pkg['info']['skipped_hets'])}** (requieren parametrización `.itp` propia)."
                )
            if pkg["build_err"]:
                st.warning("El paquete se generó, pero la construcción con GROMACS falló: " + pkg["build_err"])
            elif pkg["built_msg"]:
                st.success(
                    "✅ Sistema construido y validado con `grompp` (minimización, NVT, NPT y producción): "
                    + pkg["built_msg"]
                )
                s_ = pkg["summary"]
                m1, m2, m3, m4 = st.columns(4)
                m1.metric("Átomos", f"{s_['atoms']:,}")
                m2.metric("Aguas", f"{s_['molecules'].get('SOL', 0):,}")
                m3.metric("Na⁺ / Cl⁻", f"{s_['molecules'].get('NA', 0)} / {s_['molecules'].get('CL', 0)}")
                m4.metric("Caja (nm)", " × ".join(f"{float(x):.1f}" for x in s_["box"]))
            else:
                st.success("✅ Paquete generado.")
            if has_lig6:
                st.caption(
                    f"Ligando: carga neta {pkg['net']:+d} · "
                    + (
                        "topología GAFF generada aquí con acpype."
                        if pkg["lig_params"]
                        else "sin topología: el script ejecutará acpype donde corras GROMACS."
                    )
                )
            if pkg["info"]["changes"]:
                st.caption(
                    "Estados de protonación respetados: "
                    + ", ".join(f"{v} × {k}" for k, v in sorted(pkg["info"]["changes"].items()))
                )
            st.download_button(
                "📥 Descargar paquete GROMACS (.zip)",
                pkg["zip"],
                file_name=f"{name6}.zip",
                mime="application/zip",
                type="primary",
                width='stretch',
                key="gm_dl",
            )
            with st.expander("📄 Archivos del paquete"):
                st.code("\n".join(pkg["files"]), language="text")
            with st.expander("▶️ run_gromacs.sh (flujo completo)"):
                st.code(pkg["script"], language="bash")
            with st.expander("⚙️ Parámetros .mdp"):
                mdp_pick = st.selectbox("Fase:", sorted(pkg["mdp"]), key="gm_mdp_pick")
                st.code(pkg["mdp"][mdp_pick], language="ini")
            if pkg["log"]:
                with st.expander("🧾 Registro de GROMACS"):
                    st.code(pkg["log"][-6000:], language="text")
        elif pkg:
            st.caption("Los ajustes han cambiado: pulsa de nuevo «Generar paquete GROMACS».")   
            
with tab6:
    st.markdown("### ⚡ Entrada para OpenMM (Dinámica Molecular en GPU)")
    st.caption("Genera un paquete en Python listo para ejecutar en clústeres GPU (SLURM) o estaciones de trabajo. "
               "Parametriza automáticamente proteínas con AMBER y ligandos pequeños con OpenFF 2.1.0.")

    if not (HAS_OB and HAS_RDKIT):
        st.error("Esta pestaña necesita Open Babel y RDKit: `pip install openbabel-wheel rdkit`.")
    else:
        cry7 = st.session_state.get("lig_prep")
        ext7 = st.session_state.get("ext_prep")

        kinds7 = ["Complejo con pose externa / docking del HPC"]
        if cry7:
            kinds7.append("Complejo con el ligando cristalográfico preparado")
        kinds7.append("Solo proteína (apo)")

        kind7 = st.radio(
            "Sistema a simular (OpenMM):",
            kinds7,
            key="omm_kind_" + hashlib.md5("|".join(kinds7).encode()).hexdigest()[:6]
        )

        mol7, lig_desc7 = None, ""
        if kind7.startswith("Complejo con pose externa"):
            up_pose7 = st.file_uploader(
                "Sube la pose del ligando (.pdbqt, .sdf, .mol2, .pdb):",
                type=["pdbqt", "sdf", "mol2", "pdb"],
                key="omm_ext_pose_file"
            )
            smi_tpl7 = st.text_input(
                "SMILES del ligando (opcional; restaura órdenes de enlace si subes un .pdbqt o .pdb):",
                key="omm_ext_smiles"
            )
            if up_pose7 is not None:
                p_txt7 = up_pose7.getvalue().decode("utf-8", errors="ignore")
                poses7, _, _ = load_poses(up_pose7.name, p_txt7, smi_tpl7.strip())
                if poses7:
                    k7 = st.selectbox(
                        "Pose:", list(range(len(poses7))), key="omm_pose",
                        format_func=lambda k: f"Pose {k + 1}" + (
                            f" · {poses7[k]['score']:.2f} kcal/mol" if poses7[k]["score"] is not None else "")
                    )
                    pose_rdmol7 = pose_mol(poses7[k7]["molblock"])
                    base_nm7 = safe_name(up_pose7.name.rsplit(".", 1)[0])
                    lig_desc7 = f"{base_nm7}_pose{k7 + 1}"

                    # Recuperar el SDF original preparado en la pestaña 3 (con H a pH y órdenes de enlace correctos)
                    orig_sdf7 = None
                    if cry7 and cry7[1]["name"] in base_nm7:
                        orig_sdf7 = cry7[1]["sdf"]
                    elif ext7:
                        for item in ext7[1]:
                            if item.get("ok") and item["name"] in base_nm7:
                                orig_sdf7 = item["sdf"]
                                break

                    if orig_sdf7:
                        tpl_mol7 = Chem.MolFromMolBlock(orig_sdf7, removeHs=False)
                        heavy_tpl7 = Chem.RemoveHs(tpl_mol7)
                        heavy_pose7 = Chem.RemoveHs(pose_rdmol7)
                        match7 = heavy_tpl7.GetSubstructMatch(heavy_pose7)
                        if match7:
                            conf_tpl7 = heavy_tpl7.GetConformer()
                            conf_pose7 = heavy_pose7.GetConformer()
                            for idx_pose, idx_tpl in enumerate(match7):
                                conf_tpl7.SetAtomPosition(idx_tpl, conf_pose7.GetAtomPosition(idx_pose))
                            Chem.SanitizeMol(heavy_tpl7)
                            mol7 = Chem.AddHs(heavy_tpl7, addCoords=True)
                        else:
                            mol7 = pose_rdmol7
                    else:
                        mol7 = pose_rdmol7
                else:
                    st.warning("No se encontraron poses válidas en el archivo subido.")

        elif kind7.startswith("Complejo con el ligando cristalográfico"):
            mol7 = Chem.MolFromMolBlock(cry7[1]["sdf"], removeHs=False)
            lig_desc7 = f"{cry7[1]['name']}_cryst"

        has_lig7 = mol7 is not None
        if has_lig7 and not any(a.GetAtomicNum() == 1 for a in mol7.GetAtoms()):
            mol7 = Chem.AddHs(mol7, addCoords=True)
            st.warning("El ligando no traía hidrógenos: se añadieron sin considerar el pH. Revisa su estado de "
                       "protonación (el PDBQT de Vina no incluye los H apolares).")

        prepared_rec7 = st.session_state.get("rec_prep")
        rec_opts7 = []
        if prepared_rec7:
            rec_opts7.append("Receptor protonado preparado (PDB2PQR/PROPKA)")
        if result is not None:
            rec_opts7.append("Proteína limpia del visor")
        rec_opts7.append("Subir archivo .pdb del receptor")

        prot_choice7 = st.radio(
            "Proteína:",
            rec_opts7,
            horizontal=True,
            key="omm_prot_" + hashlib.md5("|".join(rec_opts7).encode()).hexdigest()[:6]
        )
        protein_text7 = None

        if prot_choice7.startswith("Receptor protonado"):
            protein_text7 = prepared_rec7[1]["pdb"]
        elif prot_choice7.startswith("Proteína limpia"):
            protein_text7 = result["cleaned"]
            st.info("Prepara el receptor en la pestaña 🧪 (con PDB2PQR + PROPKA) para conservar los estados "
                    "de protonación de His, Asp y Glu.")
        else:
            up_prot7 = st.file_uploader("Sube el receptor (.pdb):", type=["pdb"], key="omm_up_prot")
            if up_prot7 is not None:
                protein_text7 = up_prot7.getvalue().decode("utf-8", errors="ignore")
                if not has_pdb:
                    pdb_name = safe_name(up_prot7.name.rsplit(".", 1)[0])
                st.caption("💡 Asegúrate de que el archivo `.pdb` subido ya contenga los hidrógenos y estados de protonación deseados (p. ej. `protein_amber.pdb`).")

        st.markdown("#### Parámetros de la simulación")
        o_a, o_b, o_c = st.columns(3)
        with o_a:
            ff7 = st.selectbox("Campo de fuerzas", ["amber14-all", "amber99sbildn", "amber03"], key="omm_ff")
        with o_b:
            water7 = st.selectbox("Agua", ["tip3p", "spce", "tip4pew"], key="omm_water")
        with o_c:
            box7 = st.selectbox("Geometría de caja", ["dodecahedron", "cubic"], key="omm_box")

        o_d, o_e, o_f = st.columns(3)
        with o_d:
            dist7 = st.number_input("Distancia al borde (nm)", 0.8, 3.0, 1.0, 0.1, key="omm_dist")
        with o_e:
            conc7 = st.number_input("Conc. NaCl (M)", 0.0, 1.0, 0.15, 0.05, key="omm_conc")
        with o_f:
            temp7 = st.number_input("Temperatura (K)", 250.0, 400.0, 300.0, 1.0, key="omm_temp")

        o_g, o_h, o_i = st.columns(3)
        with o_g:
            pres7 = st.number_input("Presión (bar)", 0.5, 10.0, 1.0, 0.5, key="omm_pres")
        with o_h:
            dt7 = st.selectbox("Paso de tiempo (fs)", [2, 1, 4], key="omm_dt")
        with o_i:
            nvt7 = st.number_input("NVT (ps)", 1.0, 5000.0, 100.0, 10.0, key="omm_nvt")

        o_j, o_k, o_l = st.columns(3)
        with o_j:
            npt7 = st.number_input("NPT (ps)", 1.0, 5000.0, 100.0, 10.0, key="omm_npt")
        with o_k:
            prod7 = st.number_input("Producción (ns)", 0.001, 10000.0, 10.0, 1.0, key="omm_prod")
        with o_l:
            part7 = st.text_input(
                "Partición SLURM (opcional):",
                value="",
                placeholder="ej. gpu",
                key="omm_part",
                help="Déjalo en blanco para usar la partición por defecto de tu clúster."
            ).strip()

        p7 = dict(
            ff=ff7, water=water7, box=box7, dist=float(dist7), conc=float(conc7),
            temp=float(temp7), pres=float(pres7), dt=dt7 / 1000.0, em_steps=5000,
            nvt_ps=float(nvt7), npt_ps=float(npt7), prod_ns=float(prod7), out_ps=10.0,
            partition=part7
        )           
                 
        prot_hash7 = hashlib.md5(protein_text7.encode()).hexdigest()[:8] if protein_text7 else "no_prot"
        sig7 = (kind7, lig_desc7, tuple(sorted(p7.items())), prot_hash7)

        if st.button("📦 Generar paquete OpenMM", type="primary", width='stretch', key="omm_go"):
            if not protein_text7:
                st.warning("Sube o selecciona primero el archivo .pdb del receptor.")
            elif kind7.startswith("Complejo") and not has_lig7:
                st.warning("Sube primero el archivo de la pose del ligando.")
            else:
                try:
                    # Filtrar HETATM no soportados automáticamente por OpenMM ForceField
                    amber_ions = {"NA", "CL", "K", "MG", "ZN", "CA", "FE", "CU", "MN"}
                    clean_prot7 = []
                    for l in protein_text7.splitlines():
                        if l.startswith(("ATOM", "TER")):
                            clean_prot7.append(l)
                        elif l.startswith("HETATM") and l[17:20].strip() in amber_ions:
                            clean_prot7.append(l)
                    filtered_prot7 = "\n".join(clean_prot7) + "\n"

                    lig_sdf7 = (Chem.MolToMolBlock(mol7) + "$$$$\n") if has_lig7 else None
                    job_tag7 = f"omm_{pdb_name}_{safe_name(lig_desc7) if has_lig7 else 'apo'}"

                    files7 = build_openmm_package(p7, filtered_prot7, ligand_sdf=lig_sdf7, job_name=job_tag7)
                    zip_omm = zip_bytes(files7)

                    st.session_state["omm_pkg"] = {
                        "sig": sig7,
                        "zip": zip_omm,
                        "script": files7["run_openmm.py"],
                        "slurm": files7["run_openmm.sh"],
                        "files": sorted(files7.keys()),
                        "name": f"{pdb_name}_{safe_name(lig_desc7) if has_lig7 else 'apo'}_openmm"
                    }
                except Exception as e:
                    st.session_state.pop("omm_pkg", None)
                    st.error(f"No se pudo generar el paquete: {e}")

        pkg7 = st.session_state.get("omm_pkg")
        if pkg7 and pkg7.get("sig") == sig7:
            st.success("✅ Paquete OpenMM generado correctamente.")
            st.download_button(
                "📥 Descargar paquete OpenMM (.zip)",
                pkg7["zip"],
                file_name=f"{pkg7['name']}.zip",
                mime="application/zip",
                type="primary",
                width='stretch',
                key="omm_dl"
            )
            with st.expander("📄 Archivos del paquete"):
                st.code("\n".join(pkg7["files"]), language="text")
            with st.expander("▶️ run_openmm.sh (SLURM)"):
                st.code(pkg7["slurm"], language="bash")
            with st.expander("🐍 Código del script Python (run_openmm.py)"):
                st.code(pkg7["script"], language="python")
        elif pkg7:
            st.caption("Los ajustes han cambiado: pulsa de nuevo «Generar paquete OpenMM».")

with tab7:
        st.markdown("### 📉 Visor y Analizador de Trayectorias GROMACS / OpenMM (`.xvg`)")
        st.caption("Sube los archivos `.xvg` generados por GROMACS (`rmsd_protein.xvg`, `rmsd_ligand.xvg`, "
                   "`rmsf.xvg`, `gyrate.xvg`, `hbond.xvg`, energía, temperatura...) para visualizar gráficas, "
                   "calcular medias ± SD en fase estacionaria y exportar figuras listas para publicación.")

        up_xvgs = st.file_uploader(
            "Sube uno o varios archivos `.xvg`:",
            type=["xvg"],
            accept_multiple_files=True,
            key="xvg_uploader"
        )

        if not up_xvgs:
            st.info("👆 Arrastra aquí tus archivos `.xvg` devueltos por el clúster (por ejemplo, los generados "
                    "automáticamente al final de `run_gromacs.sh`).")
        else:
            parsed_files = {}
            for f_xvg in up_xvgs:
                try:
                    raw_txt = f_xvg.getvalue().decode("utf-8", errors="ignore")
                    parsed_files[f_xvg.name] = parse_xvg(raw_txt)
                except Exception as e:
                    st.error(f"Error al leer `{f_xvg.name}`: {e}")

            if parsed_files:
                c_ctrl1, c_ctrl2, c_ctrl3 = st.columns([1.2, 1, 1])
                with c_ctrl1:
                    dark_xvg = st.checkbox("Tema oscuro en gráficas", value=True, key="xvg_dark")
                with c_ctrl2:
                    smooth_xvg = st.slider("Suavizado (media móvil, puntos)", 1, 50, 1, key="xvg_smooth")
                with c_ctrl3:
                    eq_pct = st.slider("Fase estacionaria (último % del eje X)", 10, 100, 50, 5, key="xvg_eq_pct",
                                       help="Porcentaje final de la trayectoria sobre el que se calculan la media y SD.")

                summary_rows = []
                for fname, pdata in parsed_files.items():
                    x_arr = pdata["x"]
                    x_start, x_end = float(x_arr.min()), float(x_arr.max())
                    span = x_end - x_start
                    win_start = x_end - span * (eq_pct / 100.0)
                    mask = (x_arr >= win_start) & (x_arr <= x_end)

                    for idx, sname in enumerate(pdata["series"]):
                        y_sub = pdata["y"][:, idx][mask] if any(mask) else pdata["y"][:, idx]
                        summary_rows.append({
                            "Archivo": fname,
                            "Métrica": pdata["title"],
                            "Serie": sname,
                            "Intervalo analizado": f"{win_start:.2f} – {x_end:.2f}",
                            "Media": round(float(y_sub.mean()), 4),
                            "SD (±)": round(float(y_sub.std()), 4),
                            "Mínimo": round(float(y_sub.min()), 4),
                            "Máximo": round(float(y_sub.max()), 4),
                        })

                st.markdown("#### 📊 Resumen estadístico (fase estacionaria)")
                st.dataframe(summary_rows, hide_index=True, width='stretch')

                # Exportar tabla resumen a CSV
                csv_lines = ["Archivo,Metrica,Serie,Intervalo,Media,SD,Minimo,Maximo"]
                for r in summary_rows:
                    csv_lines.append(
                        f"\"{r['Archivo']}\",\"{r['Métrica']}\",\"{r['Serie']}\","
                        f"\"{r['Intervalo analizado']}\",{r['Media']},{r['SD (±)']},{r['Mínimo']},{r['Máximo']}"
                    )
                st.download_button(
                    "📥 Descargar tabla estadística (.csv)",
                    "\n".join(csv_lines).encode("utf-8"),
                    file_name="resumen_MD_xvg.csv",
                    mime="text/csv",
                    key="xvg_dl_csv"
                )

                st.markdown("---")
                st.markdown("#### 📈 Gráficas interactivas y exportación para publicación")

                for fname, pdata in parsed_files.items():
                    with st.container(border=True):
                        x_arr = pdata["x"]
                        x_min_val, x_max_val = float(x_arr.min()), float(x_arr.max())
                        span = max(x_max_val - x_min_val, 1e-6)
                        default_w0 = x_max_val - span * (eq_pct / 100.0)

                        st.markdown(f"**`{fname}`** — *{pdata['title']}*")
                        is_rmsf = "rmsf" in fname.lower() or "residue" in pdata["xlabel"].lower()

                        if not is_rmsf and x_max_val > x_min_val:
                            w_range = st.slider(
                                f"Ventana de promediado ({pdata['xlabel']}):",
                                min_value=x_min_val,
                                max_value=x_max_val,
                                value=(float(default_w0), float(x_max_val)),
                                key=f"win_{fname}"
                            )
                            fig = render_xvg_figure(
                                pdata, w_range[0], w_range[1],
                                dark=dark_xvg, show_window=True, smooth_win=smooth_xvg
                            )
                        else:
                            fig = render_xvg_figure(
                                pdata, x_min_val, x_max_val,
                                dark=dark_xvg, show_window=False, smooth_win=1
                            )

                        st.pyplot(fig, width='stretch')

                        buf_png = io.BytesIO()
                        fig.savefig(buf_png, format="png", dpi=300, bbox_inches="tight")
                        buf_svg = io.BytesIO()
                        fig.savefig(buf_svg, format="svg", bbox_inches="tight")
                        import matplotlib.pyplot as plt
                        plt.close(fig)

                        dl1, dl2 = st.columns(2)
                        with dl1:
                            st.download_button(
                                f"📥 PNG 300 DPI ({fname}.png)",
                                buf_png.getvalue(),
                                file_name=f"{fname.rsplit('.', 1)[0]}.png",
                                mime="image/png",
                                width='stretch',
                                key=f"png_{fname}"
                            )
                        with dl2:
                            st.download_button(
                                f"📥 Vectorial SVG ({fname}.svg)",
                                buf_svg.getvalue(),
                                file_name=f"{fname.rsplit('.', 1)[0]}.svg",
                                mime="image/svg+xml",
                                width='stretch',
                                key=f"svg_{fname}"
                            )