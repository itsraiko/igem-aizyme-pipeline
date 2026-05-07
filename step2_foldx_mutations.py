#!/usr/bin/env python3
"""
Step 2: FoldX ile Kritik Rezidü Mutasyonları

Kritik rezidüler: Cys112, Thr113, Ser168, Ser170 (hepsi zincir A)
Her rezidü için 19 farklı amino asit ile tek tek değiştirilir.

Her mutant için FoldX şunu hesaplar:
  • ΔΔG_stabilite (BuildModel): Mutasyonun protein katlanmasına etkisi.
    Negatif → stabilize edici (bağlanma açısından elverişli olabilir)
    Pozitif  → destabilize edici

NOT: FoldX arsenat (ART, inorganik HETATM) için parametre içermez;
doğrudan ΔG_bind hesaplayamaz. Bu nedenle:
  - ΔΔG_stabilite binding site yakınında = bağlanmaya dolaylı etki göstergesi
  - Gerçek ΔG_bind için MM-GBSA adımı (step1_mmgbsa.py) kullanılır

Çıktı:
  • results/foldx/foldx_mutations.csv   — tam tablo
  • results/foldx/work/<mutasyon>/       — FoldX çalışma dosyaları
  • results/foldx/work/<mutasyon>_complex.pdb — mutant yapı (protein + ligand)

FoldX: /home/ege/Desktop/igem/design_foldx/foldx/foldx
PDB  : /home/ege/Desktop/igem/design_foldx/6XL2.pdb
"""

import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd

# ─── Sabitler ─────────────────────────────────────────────────────────────────
IGEM_DIR      = Path("/home/ege/Desktop/igem")
FOLDX_BIN     = IGEM_DIR / "design_foldx" / "foldx" / "foldx"
PDB_FILE      = IGEM_DIR / "design_foldx" / "6XL2.pdb"
RESULTS_DIR   = IGEM_DIR / "results" / "foldx"
WORK_DIR      = RESULTS_DIR / "work"

LIGAND_RESNAME = "ART"
LIGAND_CHAIN   = "B"
PROTEIN_CHAIN  = "A"

# 20 standart amino asit (tek harf)
ALL_AA = list("ACDEFGHIKLMNPQRSTVWY")

FOLDX_TIMEOUT = 600   # saniye


# ─── Yardımcı ─────────────────────────────────────────────────────────────────

def run(cmd: str, cwd: Path = None, timeout: int = FOLDX_TIMEOUT) -> str:
    """Komutu çalıştırır, stdout+stderr döner."""
    result = subprocess.run(
        cmd, shell=True,
        cwd=str(cwd) if cwd else None,
        capture_output=True, text=True,
        timeout=timeout
    )
    return result.stdout + result.stderr


# ─── PDB Hazırlama ────────────────────────────────────────────────────────────

def extract_ligand_lines(src_pdb: Path) -> List[str]:
    """ART HETATM satırlarını çıkarır; zinciri B yapar."""
    out = []
    with open(src_pdb) as f:
        for line in f:
            if line.startswith("HETATM") and line[17:20].strip() == LIGAND_RESNAME:
                line = line[:21] + LIGAND_CHAIN + line[22:]
                out.append(line)
    return out


def write_protein_only_pdb(src_pdb: Path, out_pdb: Path):
    """Yalnızca ATOM satırlarını yazar; altloc A tutulur, diğerleri atılır."""
    with open(src_pdb) as fin, open(out_pdb, "w") as fout:
        for line in fin:
            if line[:4] != "ATOM":
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            fout.write(line[:16] + " " + line[17:])
        fout.write("END\n")


def add_ligand_to_pdb(protein_pdb: Path, ligand_lines: List[str], out_pdb: Path):
    """Onarılmış protein PDB'sine ART HETATM satırlarını ekler."""
    with open(protein_pdb) as f:
        prot = [line for line in f if line.strip() not in ("END", "")]
    # Son TER'den sonra END'i kaldır
    while prot and prot[-1].strip() in ("END", "TER"):
        prot.pop()
    with open(out_pdb, "w") as fout:
        fout.writelines(prot)
        fout.write("TER\n")
        fout.writelines(ligand_lines)
        fout.write("END\n")


def repair_pdb(protein_only_pdb: Path, work_dir: Path) -> Path:
    """FoldX RepairPDB; onarılmış PDB yolunu döner."""
    dst = work_dir / protein_only_pdb.name
    if dst != protein_only_pdb:
        shutil.copy(protein_only_pdb, dst)

    print("  RepairPDB çalıştırılıyor...", end=" ", flush=True)
    cmd = (f"{FOLDX_BIN} --command=RepairPDB "
           f"--pdb={protein_only_pdb.name} "
           f"--water=-IGNORE "
           f"--output-dir={work_dir}")
    out = run(cmd, cwd=work_dir)

    repaired = work_dir / f"{protein_only_pdb.stem}_Repair.pdb"
    if not repaired.exists():
        print("HATA")
        print(out[-500:])
        sys.exit(1)
    print("OK")
    return repaired


# ─── FoldX Stabilite ─────────────────────────────────────────────────────────

def get_stability(pdb_path: Path, work_dir: Path) -> float:
    """FoldX Stability komutu; toplam enerjiyi döner (kcal/mol)."""
    local = work_dir / pdb_path.name
    if local != pdb_path:
        shutil.copy(pdb_path, local)

    cmd = (f"{FOLDX_BIN} --command=Stability "
           f"--pdb={pdb_path.name} "
           f"--water=-IGNORE "
           f"--output-dir={work_dir}")
    run(cmd, cwd=work_dir)

    st_file = work_dir / f"{pdb_path.stem}_0_ST.fxout"
    if not st_file.exists():
        return float("nan")

    with open(st_file) as f:
        line = f.readline().strip()
    parts = line.split("\t")
    try:
        return float(parts[1])
    except (IndexError, ValueError):
        return float("nan")


# ─── FoldX BuildModel ─────────────────────────────────────────────────────────

def write_mutation_file(orig_aa: str, chain: str, resnum: int,
                        new_aa: str, mut_file: Path):
    mut_file.write_text(f"{orig_aa}{chain}{resnum}{new_aa};\n")


def run_build_model(template_pdb: Path, mut_file: Path,
                    work_dir: Path) -> Tuple[float, Path]:
    """
    BuildModel çalıştırır.
    Döner: (ortalama_ddG_kcal_mol, mutant_protein_pdb)
    """
    pdb_name = template_pdb.name
    pdb_stem = template_pdb.stem

    local = work_dir / pdb_name
    if local != template_pdb:
        shutil.copy(template_pdb, local)

    cmd = (
        f"{FOLDX_BIN} --command=BuildModel "
        f"--pdb={pdb_name} "
        f"--mutant-file={mut_file.name} "
        f"--numberOfRuns=3 "
        f"--out-pdb=true "
        f"--moveNeighbours=true "
        f"--water=-IGNORE "
        f"--output-dir={work_dir}"
    )
    run(cmd, cwd=work_dir)

    dif_file = work_dir / f"Dif_{pdb_stem}.fxout"
    ddg = _parse_dif(dif_file)

    mutant_pdb = work_dir / f"{pdb_stem}_1.pdb"
    return ddg, (mutant_pdb if mutant_pdb.exists() else None)


def _parse_dif(dif_file: Path) -> float:
    if not dif_file.exists():
        return float("nan")
    values = []
    with open(dif_file) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("Pdb", "#", "pdb")):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                try:
                    values.append(float(parts[1]))
                except ValueError:
                    pass
    return round(sum(values) / len(values), 4) if values else float("nan")


def _parse_raw(raw_file: Path) -> Dict:
    """
    Raw_*.fxout'tan tüm enerji bileşenlerini okur (3 run ortalaması alınır).
    Sütun başlıkları: total, backbone_hbond, sidechain_hbond, vdw,
                      electrostatic, solvation_polar, solvation_hydrophobic,
                      vdw_clashes, entropy_sc, entropy_mc
    """
    cols = ["total", "backbone_hbond", "sidechain_hbond", "vdw",
            "electrostatic", "solvation_polar", "solvation_hydrophobic",
            "vdw_clashes", "entropy_sc", "entropy_mc"]
    result = {c: float("nan") for c in cols}

    if not raw_file.exists():
        return result

    data_rows = []
    with open(raw_file) as f:
        for line in f:
            if not line.strip() or line.startswith(("Pdb", "#")):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            try:
                row = [float(p) for p in parts[1:len(cols)+1]]
                data_rows.append(row)
            except ValueError:
                pass

    if data_rows:
        for i, c in enumerate(cols):
            vals = [r[i] for r in data_rows if i < len(r)]
            result[c] = round(sum(vals) / len(vals), 4) if vals else float("nan")

    return result


# ─── Temizlik ─────────────────────────────────────────────────────────────────

def cleanup_foldx_files(work_dir: Path):
    keep = {".fxout", ".pdb", ".txt"}
    for f in work_dir.iterdir():
        if f.is_file() and f.suffix not in keep:
            try:
                f.unlink()
            except Exception:
                pass


# ─── Ana Pipeline ─────────────────────────────────────────────────────────────

def run_foldx_pipeline():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    print("\n--- PDB Hazırlama ---")
    ligand_lines = extract_ligand_lines(PDB_FILE)
    print(f"  Arsenat HETATM satırı: {len(ligand_lines)}")

    prot_only_pdb = WORK_DIR / "6XL2_protein_only.pdb"
    write_protein_only_pdb(PDB_FILE, prot_only_pdb)

    # RepairPDB (yalnızca protein)
    repaired_prot = repair_pdb(prot_only_pdb, WORK_DIR)

    # WT bağlanma geometrisi referansı için kompleks PDB
    wt_complex_pdb = WORK_DIR / "6XL2_WT_complex.pdb"
    add_ligand_to_pdb(repaired_prot, ligand_lines, wt_complex_pdb)
    print(f"  WT kompleks PDB hazır: {wt_complex_pdb.name}")

    # WT toplam enerjisi (referans)
    wt_stab_dir = WORK_DIR / "WT_stability"
    wt_stab_dir.mkdir(exist_ok=True)
    wt_total_energy = get_stability(repaired_prot, wt_stab_dir)
    print(f"  WT toplam enerji: {wt_total_energy:.4f} kcal/mol")

    # ─── Mutasyon Döngüsü ────────────────────────────────────────────────────
    residue_info = [
        ("C", PROTEIN_CHAIN, 112, "Cys112"),
        ("T", PROTEIN_CHAIN, 113, "Thr113"),
        ("S", PROTEIN_CHAIN, 168, "Ser168"),
        ("S", PROTEIN_CHAIN, 170, "Ser170"),
    ]

    results = []
    total = sum(19 for _ in residue_info)
    design_no = 0   # 1'den başlayan sıralı tasarım numarası

    print(f"\n--- FoldX Mutasyon Döngüsü ({total} mutasyon) ---")

    for (orig_aa, chain, resnum, label) in residue_info:
        target_aas = [aa for aa in ALL_AA if aa != orig_aa]

        for new_aa in target_aas:
            design_no += 1
            design_id  = f"design_{design_no:03d}"   # design_001 … design_076
            mut_label  = f"{orig_aa}{chain}{resnum}{new_aa}"   # örn: CA112G
            print(f"  [{design_no:2d}/{total}] {design_id}  {label}→{new_aa}  ({mut_label})",
                  end="  ", flush=True)

            mut_dir = WORK_DIR / design_id
            mut_dir.mkdir(exist_ok=True)

            # Mutasyon dosyası
            mut_file = mut_dir / "individual_list.txt"
            write_mutation_file(orig_aa, chain, resnum, new_aa, mut_file)

            # BuildModel (protein only — ligand HETATM zaten atılmış)
            ddg, mutant_prot_pdb = run_build_model(
                repaired_prot, mut_file, mut_dir
            )

            # Mutant enerji bileşenleri
            raw_file = mut_dir / f"{repaired_prot.stem}_1.fxout"
            if not raw_file.exists():
                raw_candidates = list(mut_dir.glob(f"Raw_{repaired_prot.stem}.fxout"))
                raw_file = raw_candidates[0] if raw_candidates else raw_file
            components = _parse_raw(raw_file)

            # Mutant toplam enerji
            mut_stab_dir = mut_dir / "stab"
            mut_stab_dir.mkdir(exist_ok=True)
            if mutant_prot_pdb and mutant_prot_pdb.exists():
                mut_total_energy = get_stability(mutant_prot_pdb, mut_stab_dir)
            else:
                mut_total_energy = float("nan")

            delta_stability = (mut_total_energy - wt_total_energy
                               if (mut_total_energy == mut_total_energy
                                   and wt_total_energy == wt_total_energy)
                               else float("nan"))

            # Mutant kompleks PDB kaydet (design_XXX_complex.pdb)
            if mutant_prot_pdb and mutant_prot_pdb.exists():
                mutant_complex_pdb = RESULTS_DIR / f"{design_id}_complex.pdb"
                add_ligand_to_pdb(mutant_prot_pdb, ligand_lines, mutant_complex_pdb)

            print(f"ΔΔG={ddg:+.3f}  ΔE_total={delta_stability:+.3f}  kcal/mol")

            row = {
                "tasarım_no":               design_id,
                "mutasyon_kodu":            mut_label,
                "orijinal_rezidü":          label,
                "yeni_aminoasit":           new_aa,
                "rezidü_numarası":          resnum,
                # Birincil metrik: ΔΔG stabilite (FoldX BuildModel)
                "ddG_stabilite":            ddg,
                # WT ve mutant toplam FoldX enerjileri
                "wt_toplam_enerji":         round(wt_total_energy, 4),
                "mutant_toplam_enerji":     round(mut_total_energy, 4),
                "delta_toplam_enerji":      round(delta_stability, 4)
                                            if delta_stability == delta_stability
                                            else float("nan"),
                # Enerji bileşenleri (mutant)
                "backbone_hbond":           components.get("backbone_hbond", float("nan")),
                "sidechain_hbond":          components.get("sidechain_hbond", float("nan")),
                "vdw":                      components.get("vdw", float("nan")),
                "electrostatic":            components.get("electrostatic", float("nan")),
                "solvation_polar":          components.get("solvation_polar", float("nan")),
                "solvation_hydrophobic":    components.get("solvation_hydrophobic", float("nan")),
                "vdw_clashes":              components.get("vdw_clashes", float("nan")),
            }
            results.append(row)
            cleanup_foldx_files(mut_dir)

    # ─── Sonuçları Kaydet ────────────────────────────────────────────────────
    df = pd.DataFrame(results)
    df_sorted = df.sort_values("ddG_stabilite", ascending=True)

    out_csv = RESULTS_DIR / "foldx_mutations.csv"
    df_sorted.to_csv(out_csv, index=False)
    print(f"\n[TAMAMLANDI] → {out_csv}")

    # ─── Özet ───────────────────────────────────────────────────────────────
    print("\n" + "=" * 72)
    print(f"WT Toplam FoldX Enerjisi : {wt_total_energy:.4f} kcal/mol")
    print("EN STABİLİZE EDİCİ 10 MUTASYON  (En Düşük ΔΔG)")
    print("=" * 72)
    cols_show = ["tasarım_no", "mutasyon_kodu", "orijinal_rezidü",
                 "ddG_stabilite", "delta_toplam_enerji", "electrostatic", "vdw"]
    print(df_sorted[cols_show].head(10).to_string(index=False))

    print("\n" + "=" * 72)
    print("KRİTİK REZİDÜ BAZINDA EN İYİ MUTASYONLAR")
    print("=" * 72)
    for label, resnum in [("Cys112", 112), ("Thr113", 113),
                           ("Ser168", 168), ("Ser170", 170)]:
        sub = df_sorted[df_sorted["rezidü_numarası"] == resnum]
        if not sub.empty:
            b = sub.iloc[0]
            print(f"  {label:8s}: {b['tasarım_no']}  {b['mutasyon_kodu']:8s}  "
                  f"ΔΔG_stab={b['ddG_stabilite']:+.3f} kcal/mol")

    return df_sorted


if __name__ == "__main__":
    print("=" * 60)
    print("ADIM 2: FoldX Mutasyon Analizi")
    print("Kritik rezidüler: Cys112, Thr113, Ser168, Ser170")
    print("Her biri × 19 AA = 76 mutasyon")
    print("=" * 60)
    run_foldx_pipeline()
