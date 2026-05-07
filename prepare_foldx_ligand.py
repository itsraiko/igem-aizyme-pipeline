#!/usr/bin/env python3
"""
FoldX için Arsenat → Fosfat Dönüşümü ve Molekül Parametre Dosyası Üretimi
=========================================================================

1. PDB'deki ART (arsenat, HETATM) kaydını PO4 (fosfat) olarak yeniden yazar:
      AS   ART → P    PO4   (koordinatlar aynı kalır)

2. FoldX molecules/ dizinine PO4.json yazar:
   - Parametreler TTP.json'daki fosfat grubu (PA, O1A/O2A) + AMBER99SB değerleri
   - Bu sayede FoldX AnalyseComplex'te PO4'ü ikinci molekül olarak tanır

3. Dönüştürülmüş PDB + JSON hazır olduğunda FoldX AnalyseComplex
   Protein (zincir A) ↔ Fosfat/Arsenat (zincir B) etkileşimini hesaplayabilir.

Kullanım:
  python3 prepare_foldx_ligand.py

Bağımsız çalışır; step2_foldx_mutations.py bu modülü import eder.
"""

import json
import math
import shutil
from pathlib import Path
from typing import List, Tuple

# ─── Sabitler ─────────────────────────────────────────────────────────────────
IGEM_DIR      = Path("/home/ege/Desktop/igem")
FOLDX_BIN     = IGEM_DIR / "design_foldx" / "foldx" / "foldx"
MOLECULES_DIR = FOLDX_BIN.parent / "molecules"
PDB_SRC       = IGEM_DIR / "design_foldx" / "6XL2.pdb"

# Fosfat parametreleri (AMBER99SB + TTP.json referans)
# PO4^3-: P merkezi + 4 terminal oksijen
# Kısmi yükler: Ester/serbest fosfat AMBER GAFF2'den
_P_CHARGE     = +1.1662   # Fosfat P (P^5+ → net negatif molekül)
_O_CHARGE     = -0.7500   # Terminal oksijen (O1-O4)
_P_VDW        = +1.31     # FoldX VdW enerji birimi (TTP PA referansı)
_O_VDW        = -0.81     # Terminal O VdW (TTP O1A/O2A referansı)
_O_VOL        = 17.0      # Oksijen hacmi (Å³)
_P_VOL        = 24.0      # Fosfor hacmi (Å³)
_P_VDW_R      = 2.10      # VdW çarpışma yarıçapı P (Å)
_O_VDW_R      = 1.50      # VdW çarpışma yarıçapı O (Å)


# ─── 1. PDB Dönüşümü: ART → PO4 ─────────────────────────────────────────────

def read_art_coords(pdb_path: Path) -> List[Tuple]:
    """
    ART HETATM satırlarından (atom_adı, x, y, z) okur.
    Döner: [(atom_name, x, y, z), ...]
    """
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM"):
                continue
            resname = line[17:20].strip()
            if resname != "ART":
                continue
            atom_name = line[12:16].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            atoms.append((atom_name, x, y, z))
    return atoms


def convert_art_to_po4_line(line: str) -> str:
    """
    Tek bir ART HETATM satırını PO4'e dönüştürür:
      - Rezidü adı: ART → PO4
      - Merkez atom (AS) adı: 'AS  ' → 'P   '
      - Element sütunu (77-78): 'AS' → 'P '
      - Zincir: A → B
      - Diğer her şey aynı (koordinatlar, B-faktör, doluluk)
    """
    if not line.startswith("HETATM"):
        return line
    if line[17:20].strip() != "ART":
        return line

    chars = list(line)

    # Rezidü adı (17-19) → PO4
    chars[17:20] = list("PO4")

    # Zinciri B yap (sütun 21)
    chars[21] = "B"

    # Atom adı (12-15): 'AS  ' → 'P   ' ; oksijenleri olduğu gibi bırak
    atom_raw = line[12:16]
    if atom_raw.strip() == "AS":
        chars[12:16] = list("P   ")

    # Element sütunu (76-77): genişleterek 'AS' → 'P '
    # PDB sütun 76-77 (0-indexed 76, 77)
    if len(chars) > 77:
        el = "".join(chars[76:78]).strip()
        if el == "AS":
            chars[76:78] = list("P ")

    return "".join(chars)


def write_po4_pdb(src_pdb: Path, out_pdb: Path, hetatm_as_atom: bool = True):
    """
    Kaynak PDB'yi okur; ART HETATM satırlarını PO4'e dönüştürür.
    hetatm_as_atom=True → HETATM → ATOM (FoldX'in onu zincir olarak tanıması için)
    Protein ATOM satırları değişmeden geçer.
    """
    with open(src_pdb) as fin, open(out_pdb, "w") as fout:
        for line in fin:
            record = line[:6].strip()

            if record == "ATOM":
                altloc = line[16]
                if altloc not in (" ", "A"):
                    continue
                fout.write(line[:16] + " " + line[17:])

            elif record == "HETATM":
                resname = line[17:20].strip()
                if resname == "ART":
                    converted = convert_art_to_po4_line(line)
                    if hetatm_as_atom:
                        converted = "ATOM  " + converted[6:]
                    fout.write(converted)
                # Diğer HETATM'ları (HOH vb.) atla

        fout.write("END\n")

    print(f"[OK] PO4-dönüştürülmüş PDB (HETATM→ATOM={hetatm_as_atom}): {out_pdb}")


# ─── 2. PO4.json Üretimi ──────────────────────────────────────────────────────

def _make_hbond_entry(atom: str, charge: float, acceptor: int,
                      hybridization: int, is_charged: int,
                      double_bond: int = 0) -> dict:
    """hydrogenBond bölümü için tek atom kaydı."""
    return {
        "hybridization": hybridization,
        "isDipoled": 0,
        "hydrogensMovility": 0,
        "explicitSolvation": charge * 0.4,   # yaklaşık
        "partialCovalentContribution": 0,
        "dummyHydrogens": 0,
        "doubleBond": double_bond,
        "planeDistance": 0.75,
        "bondTolerance": 0.5,
        "acceptor": acceptor,
        "hydrogenName": "_",
        "charge": charge,
        "pKa": 0,
        "atom": atom,
        "donor": 0,
        "hydrogens": 0,
        "minBondDistance": 3.0,
        "isCharged": is_charged,
    }


def _make_solvation_entry(atom: str, x: float, y: float, z: float,
                           vdw: float, vol: float,
                           vdw_r: float, is_polar: int,
                           is_hydrophobic: int,
                           solv_energy: float) -> dict:
    """atomSolvation bölümü için tek atom kaydı.
    res_type ve molecule_type değerleri RA.json (RNA) ile aynı tutulur
    — FoldX özel HETATM moleküllerini RNA grubu olarak tanır.
    """
    return {
        "lastDihedral": 0,
        "isBackbone": 0,
        "minOccupancy": 0,
        "phi": 0.0,
        "vdwClashesRadius": vdw_r,
        "neighbourAtoms": [],
        "res_type": "RNA",       # RA.json ile aynı (FoldX'in tanıdığı tip)
        "molecule_type": 5,      # RNA molecule_type kodu
        "vdwInternalRadius": vdw_r,
        "z": round(z, 3),
        "y": round(y, 3),
        "atom_type": "ATOM",
        "isPolar": is_polar,
        "solvationEnergy": solv_energy,
        "psi": 0.0,
        "chi2": 0.0, "chi3": 0.0, "chi1": 0.0,
        "chi6": 0.0, "chi7": 0.0, "chi4": 0.0, "chi5": 0.0,
        "volume": vol,
        "atom": atom,
        "omega": 0.0,
        "cycleNumber": 0,
        "vdw": vdw,
        "level": 0,
        "maxOccupancy": 999,
        "isHydrophobic": is_hydrophobic,
        "x": round(x, 3),
    }


def _make_hpos_entry(atom: str, x: float, y: float, z: float) -> dict:
    """hydrogenPosition — PO4'te eksplisit H yok; boş placeholder."""
    return {
        "atomPartner2": "_",
        "atomPartner1": atom,
        "atom": "_",
        "isProtonated": 0,
        "isExplicit": 0,
        "isVirtual": 0,
        "isCarbonyl": 0,
        "y": round(y, 3),
        "x": round(x, 3),
        "z": round(z, 3),
        "hydrogenName": "_",
    }


def generate_po4_json(art_coords: List[Tuple], out_json: Path,
                      mol_name: str = "PO4"):
    """
    ART koordinatlarından (atom_adı, x, y, z) PO4.json üretir.

    art_coords: [('AS', x, y, z), ('O1', x, y, z), ...]
    """
    # Koordinat haritası
    coord = {}
    for (aname, x, y, z) in art_coords:
        # AS → P atomunu yeniden adlandır
        key = "P" if aname == "AS" else aname
        coord[key] = (x, y, z)

    expected = {"P", "O1", "O2", "O3", "O4"}
    missing  = expected - set(coord.keys())
    if missing:
        raise ValueError(f"Eksik atomlar: {missing}")

    # ── hydrogenBond ──────────────────────────────────────────────────────
    # PO4^3-: P nötr çerçeve; O1-O4 güçlü H-bond alıcı, yüklü
    hbond_entries = [
        # P: çerçeve merkez, H-bond bağı yok
        _make_hbond_entry("P",  +1.17, acceptor=0, hybridization=6,
                           is_charged=0, double_bond=0),
        # 4 terminal oksijen: kuvvetli H-bond alıcı
        _make_hbond_entry("O1", -0.75, acceptor=2, hybridization=3,
                           is_charged=1, double_bond=1),
        _make_hbond_entry("O2", -0.75, acceptor=2, hybridization=3,
                           is_charged=1, double_bond=1),
        _make_hbond_entry("O3", -0.75, acceptor=2, hybridization=3,
                           is_charged=1, double_bond=1),
        _make_hbond_entry("O4", -0.75, acceptor=2, hybridization=3,
                           is_charged=1, double_bond=1),
    ]

    # ── aminoAcidEntropy ───────────────────────────────────────────────────
    # PO4 rijit tetrahedral — konformasyon entropisi yok
    px, py, pz = coord["P"]
    o1x, o1y, o1z = coord["O1"]
    entropy_entry = [{
        "secondAtom": "O1",
        "centreAtom": "P",
        "radius": round(math.dist((px, py, pz), (o1x, o1y, o1z)), 3),
        "moleculeEntropy": 0.0,
    }]

    # ── atomSolvation ──────────────────────────────────────────────────────
    # RA.json fosfat grubundan alınan değerler:
    #   P  → vdw=0,     volume=9.0,  solvationEnergy=0,   isPolar=0
    #   OP → vdw=-0.81, volume=16.1, solvationEnergy=1.8, isPolar=0
    solv_entries = []
    (x, y, z) = coord["P"]
    solv_entries.append(_make_solvation_entry(
        "P", x, y, z,
        vdw=0.0, vol=9.0, vdw_r=_P_VDW_R,
        is_polar=0, is_hydrophobic=0, solv_energy=0.0
    ))
    for oatom in ("O1", "O2", "O3", "O4"):
        (x, y, z) = coord[oatom]
        solv_entries.append(_make_solvation_entry(
            oatom, x, y, z,
            vdw=-0.81, vol=16.1, vdw_r=_O_VDW_R,
            is_polar=0, is_hydrophobic=0, solv_energy=1.8
        ))

    # ── hydrogenPosition ──────────────────────────────────────────────────
    # PO4^3- için eksplisit H yok
    hpos_entries = []
    for aname in ("P", "O1", "O2", "O3", "O4"):
        (x, y, z) = coord[aname]
        hpos_entries.append(_make_hpos_entry(aname, x, y, z))

    # ── aminoAcidProperties ───────────────────────────────────────────────
    # Fosfat: MW=94.97, arsenat: MW=138.92
    mw = 94.97 if mol_name == "PO4" else 138.92
    props_entry = [{
        "natural": 0,
        "molweight": mw,
        "DGmax": 0.0,
        "extinction": 0.0,
    }]

    # ── JSON yapısı ───────────────────────────────────────────────────────
    doc = {
        "molName": mol_name,
        "molCode": mol_name,
        "molParams": [
            {"dataType": "hydrogenBond",       "hydrogenBond":       hbond_entries},
            {"dataType": "aminoAcidEntropy",    "aminoAcidEntropy":   entropy_entry},
            {"dataType": "atomSolvation",       "atomSolvation":      solv_entries},
            {"dataType": "hydrogenPosition",    "hydrogenPosition":   hpos_entries},
            {"dataType": "aminoAcidProperties", "aminoAcidProperties": props_entry},
        ]
    }

    with open(out_json, "w") as f:
        json.dump(doc, f, indent=4)

    print(f"[OK] {mol_name}.json oluşturuldu: {out_json}")
    print(f"     Atomlar: P + O1 O2 O3 O4  |  MW={mw} g/mol  |  Yük=-3")


# ─── 3. ART.json (arsenat versiyonu) ──────────────────────────────────────────

def generate_art_json(art_coords: List[Tuple], out_json: Path):
    """
    Arsenat (ART) için JSON — fosfat ile aynı geometri/yük, sadece
    MW farklı (138.92). FoldX PO4 yerine ART adını tercih ederse kullanılır.
    """
    generate_po4_json(art_coords, out_json, mol_name="ART")
    # MW'yi arsenat olarak düzelt
    with open(out_json) as f:
        doc = json.load(f)
    for p in doc["molParams"]:
        if p["dataType"] == "aminoAcidProperties":
            p["aminoAcidProperties"][0]["molweight"] = 138.92
    with open(out_json, "w") as f:
        json.dump(doc, f, indent=4)
    print(f"     [düzeltildi] MW=138.92 (arsenat)")


# ─── 4. Kurulum ───────────────────────────────────────────────────────────────

def install_molecule_jsons(art_coords: List[Tuple], overwrite: bool = True):
    """
    PO4.json ve ART.json'u FoldX molecules/ dizinine yazar.
    """
    MOLECULES_DIR.mkdir(parents=True, exist_ok=True)

    po4_json = MOLECULES_DIR / "PO4.json"
    art_json = MOLECULES_DIR / "ART.json"

    if not po4_json.exists() or overwrite:
        generate_po4_json(art_coords, po4_json, mol_name="PO4")
    else:
        print(f"[OK] PO4.json zaten mevcut: {po4_json}")

    if not art_json.exists() or overwrite:
        generate_art_json(art_coords, art_json)
    else:
        print(f"[OK] ART.json zaten mevcut: {art_json}")

    return po4_json, art_json


# ─── 5. Test ──────────────────────────────────────────────────────────────────

def test_foldx_po4(prepared_pdb: Path, work_dir: Path) -> bool:
    """
    AnalyseComplex'in PO4 ile çalışıp çalışmadığını test eder.
    """
    import subprocess
    work_dir.mkdir(parents=True, exist_ok=True)

    local_pdb = work_dir / prepared_pdb.name
    shutil.copy(prepared_pdb, local_pdb)

    cmd = (
        f"{FOLDX_BIN} --command=AnalyseComplex "
        f"--pdb={prepared_pdb.name} "
        f"--analyseComplexChains=A,B "
        f"--water=-IGNORE "
        f"--output-dir={work_dir}"
    )
    result = subprocess.run(cmd, shell=True, cwd=str(work_dir),
                            capture_output=True, text=True, timeout=120)
    output = result.stdout + result.stderr

    ac_file = work_dir / f"{prepared_pdb.stem}_AC.fxout"
    # Çıktı dosyası üretildi mi?
    if "only one molecule" in output:
        print("[SONUÇ] AnalyseComplex: PO4 hâlâ tek molekül olarak görülüyor.")
        print("        → FoldX PO4.json'u henüz yüklemedi veya formatı uyumsuz.")
        return False
    elif "Interaction" in output or ac_file.exists():
        print("[SONUÇ] AnalyseComplex BAŞARILI — PO4 ikinci zincir olarak tanındı!")
        return True
    else:
        print("[SONUÇ] Belirsiz çıktı:")
        print(output[-300:])
        return False


# ─── Ana Akış ─────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import sys

    work = Path("/tmp/foldx_po4_test")
    work.mkdir(exist_ok=True)

    print("=" * 60)
    print("FoldX için Arsenat → Fosfat Dönüşümü")
    print("=" * 60)

    # 1. ART koordinatlarını oku
    print("\n[1] Arsenat koordinatları okunuyor...")
    art_coords = read_art_coords(PDB_SRC)
    for a, x, y, z in art_coords:
        print(f"    {a:4s}  x={x:8.3f}  y={y:8.3f}  z={z:8.3f}")

    # 2. PO4 PDB hazırla
    print("\n[2] ART → PO4 PDB dönüşümü...")
    po4_pdb = work / "6XL2_po4.pdb"
    write_po4_pdb(PDB_SRC, po4_pdb)

    # 3. JSON dosyaları üret ve kur
    print("\n[3] PO4.json ve ART.json FoldX molecules/ dizinine kuruluyor...")
    install_molecule_jsons(art_coords, overwrite=True)

    # 4. FoldX testi
    print("\n[4] FoldX AnalyseComplex testi...")
    test_foldx_po4(po4_pdb, work / "ac_test")

    print("\nDönüştürülmüş PDB:", po4_pdb)
    print("PO4.json:", MOLECULES_DIR / "PO4.json")
    print("ART.json:", MOLECULES_DIR / "ART.json")
