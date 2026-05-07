#!/usr/bin/env python3
"""
iGEM İş Akışı — Ana Orkestratör
================================
ADIM 1: MM-GBSA  (gmx_MMPBSA, igem conda ortamı)
ADIM 2: FoldX Mutasyon (Cys112, Thr113, Ser168, Ser170) → design_001 … design_076
ADIM 3: Final özet CSV — WT kontrol + tüm tasarımlar, en iyi skordan kötüye sıralı

Kullanım:
  python run_workflow.py          # Her adımı çalıştır
  python run_workflow.py --step=1 # Sadece MM-GBSA
  python run_workflow.py --step=2 # Sadece FoldX
  python run_workflow.py --step=3 # Sadece final CSV (önceki sonuçlardan)
"""

import argparse
import math
import sys
import time
from pathlib import Path

import pandas as pd

IGEM_DIR    = Path("/home/ege/Desktop/igem")
RESULTS_DIR = IGEM_DIR / "results"


def header(msg: str):
    width = 62
    print("\n" + "=" * width)
    print(f"  {msg}")
    print("=" * width)


# ─── Adım 1 ──────────────────────────────────────────────────────────────────

def step1_mmgbsa():
    header("ADIM 1 / 3  —  MM-GBSA Bağlanma Enerjisi (WT Kontrol)")
    sys.path.insert(0, str(IGEM_DIR))
    import importlib
    mod = importlib.import_module("step1_mmgbsa")
    mod.run_mmgbsa()
    mod.parse_results()


# ─── Adım 2 ──────────────────────────────────────────────────────────────────

def step2_foldx():
    header("ADIM 2 / 3  —  FoldX Mutasyon Analizi (design_001 … design_076)")
    sys.path.insert(0, str(IGEM_DIR))
    import importlib
    mod = importlib.import_module("step2_foldx_mutations")
    mod.run_foldx_pipeline()


# ─── Adım 3: Final Özet CSV ──────────────────────────────────────────────────

def _parse_mmgbsa_result() -> dict:
    """
    FINAL_RESULTS_MMGBSA.dat veya .csv dosyasından WT bağlanma enerjisini okur.
    Döner: {"DELTA_G_bind": float, "DELTA_G_bind_std": float, ...}
    """
    dat_file = RESULTS_DIR / "mmgbsa" / "FINAL_RESULTS_MMGBSA.dat"
    csv_file = RESULTS_DIR / "mmgbsa" / "FINAL_RESULTS_MMGBSA.csv"

    result = {
        "wt_DELTA_G_bind":     float("nan"),
        "wt_DELTA_G_bind_std": float("nan"),
        "wt_MM":               float("nan"),
        "wt_GB":               float("nan"),
        "wt_SURF":             float("nan"),
    }

    # .csv dosyası öncelikli (daha kolay parse)
    if csv_file.exists():
        try:
            df = pd.read_csv(csv_file)
            # gmx_MMPBSA CSV formatı: sütunlar DELTA_G, DELTA_G_std, MM, GB, SURF vb.
            for col in df.columns:
                col_l = col.strip().lower()
                if "delta_g" in col_l and "std" not in col_l:
                    result["wt_DELTA_G_bind"] = float(df[col].iloc[-1])
                elif "delta_g" in col_l and "std" in col_l:
                    result["wt_DELTA_G_bind_std"] = float(df[col].iloc[-1])
                elif col_l in ("mm", "delta_mm"):
                    result["wt_MM"] = float(df[col].iloc[-1])
                elif col_l in ("gb", "delta_gb"):
                    result["wt_GB"] = float(df[col].iloc[-1])
                elif col_l in ("surf", "delta_surf"):
                    result["wt_SURF"] = float(df[col].iloc[-1])
            return result
        except Exception:
            pass

    # .dat dosyasından manuel parse
    if dat_file.exists():
        with open(dat_file) as f:
            for line in f:
                line = line.strip()
                if line.startswith("DELTA G"):
                    parts = line.split()
                    try:
                        result["wt_DELTA_G_bind"] = float(parts[-2])
                        result["wt_DELTA_G_bind_std"] = float(parts[-1])
                    except (IndexError, ValueError):
                        pass
                elif line.startswith("VDWAALS") or line.startswith("EEL"):
                    pass   # MM bileşenleri gerekirse genişletilebilir
    return result


def step3_final_csv():
    """
    WT kontrol + tüm tasarımları (design_001 … design_076) birleştiren
    final özet CSV oluşturur. ΔΔG_stabilite'ye göre en iyiden kötüye sıralanır.
    """
    header("ADIM 3 / 3  —  Final Özet CSV Oluşturuluyor")

    # ── MM-GBSA sonuçları (WT) ───────────────────────────────────────────
    wt_data = _parse_mmgbsa_result()
    wt_dg   = wt_data["wt_DELTA_G_bind"]
    print(f"  WT MM-GBSA ΔG_bind = {wt_dg:.3f} kcal/mol")

    # ── FoldX sonuçları ──────────────────────────────────────────────────
    foldx_csv = RESULTS_DIR / "foldx" / "foldx_mutations.csv"
    if not foldx_csv.exists():
        print(f"  [UYARI] FoldX sonuç dosyası bulunamadı: {foldx_csv}")
        df_foldx = pd.DataFrame()
    else:
        df_foldx = pd.read_csv(foldx_csv)
        print(f"  FoldX tasarım sayısı: {len(df_foldx)}")

    # ── WT kontrol satırı ────────────────────────────────────────────────
    wt_row = {
        "tasarım_no":            "WT_6xl2",
        "mutasyon_kodu":         "WT",
        "orijinal_rezidü":       "Kontrol",
        "yeni_aminoasit":        "-",
        "rezidü_numarası":       0,
        "ddG_stabilite":         0.0,      # WT referans
        "wt_toplam_enerji":      float("nan"),
        "mutant_toplam_enerji":  float("nan"),
        "delta_toplam_enerji":   0.0,
        "backbone_hbond":        float("nan"),
        "sidechain_hbond":       float("nan"),
        "vdw":                   float("nan"),
        "electrostatic":         float("nan"),
        "solvation_polar":       float("nan"),
        "solvation_hydrophobic": float("nan"),
        "vdw_clashes":           float("nan"),
        # MM-GBSA (sadece WT'de dolu)
        "mmgbsa_dG_bind":        round(wt_dg, 4) if not math.isnan(wt_dg) else float("nan"),
        "mmgbsa_dG_bind_std":    round(wt_data["wt_DELTA_G_bind_std"], 4)
                                 if not math.isnan(wt_data["wt_DELTA_G_bind_std"]) else float("nan"),
        "mmgbsa_MM":             round(wt_data["wt_MM"], 4) if not math.isnan(wt_data["wt_MM"]) else float("nan"),
        "mmgbsa_GB":             round(wt_data["wt_GB"], 4) if not math.isnan(wt_data["wt_GB"]) else float("nan"),
        "mmgbsa_SURF":           round(wt_data["wt_SURF"], 4) if not math.isnan(wt_data["wt_SURF"]) else float("nan"),
    }

    # ── Mutant satırlarına MM-GBSA sütunlarını ekle (boş) ────────────────
    if not df_foldx.empty:
        for col in ["mmgbsa_dG_bind", "mmgbsa_dG_bind_std",
                    "mmgbsa_MM", "mmgbsa_GB", "mmgbsa_SURF"]:
            df_foldx[col] = float("nan")

        # WT satırını ekle
        df_combined = pd.concat(
            [pd.DataFrame([wt_row]), df_foldx],
            ignore_index=True
        )
    else:
        df_combined = pd.DataFrame([wt_row])

    # ── Sütun sırası düzenle ─────────────────────────────────────────────
    col_order = [
        "tasarım_no", "mutasyon_kodu", "orijinal_rezidü", "yeni_aminoasit",
        "rezidü_numarası",
        "ddG_stabilite", "delta_toplam_enerji",
        "mmgbsa_dG_bind", "mmgbsa_dG_bind_std",
        "mmgbsa_MM", "mmgbsa_GB", "mmgbsa_SURF",
        "wt_toplam_enerji", "mutant_toplam_enerji",
        "backbone_hbond", "sidechain_hbond", "vdw",
        "electrostatic", "solvation_polar", "solvation_hydrophobic", "vdw_clashes",
    ]
    col_order = [c for c in col_order if c in df_combined.columns]
    df_combined = df_combined[col_order]

    # ── Sıralama: WT önce, sonra ΔΔG_stabilite'ye göre küçükten büyüğe ──
    df_mutants = df_combined[df_combined["tasarım_no"] != "WT_6xl2"].copy()
    df_wt      = df_combined[df_combined["tasarım_no"] == "WT_6xl2"].copy()
    df_mutants_sorted = df_mutants.sort_values("ddG_stabilite", ascending=True)
    df_final = pd.concat([df_wt, df_mutants_sorted], ignore_index=True)

    # ── Kaydet ───────────────────────────────────────────────────────────
    RESULTS_DIR.mkdir(exist_ok=True)
    out_csv = RESULTS_DIR / "igem_final_sonuclar.csv"
    df_final.to_csv(out_csv, index=False)

    print(f"\n  Kaydedildi → {out_csv}")

    # ── Ekran özeti ──────────────────────────────────────────────────────
    print("\n" + "=" * 72)
    print("FINAL SONUÇLAR  (WT kontrol + En iyi 10 tasarım)")
    print("=" * 72)
    show_cols = ["tasarım_no", "mutasyon_kodu", "orijinal_rezidü",
                 "ddG_stabilite", "delta_toplam_enerji", "mmgbsa_dG_bind"]
    show_cols = [c for c in show_cols if c in df_final.columns]
    print(df_final[show_cols].head(11).to_string(index=False))

    print("\n" + "=" * 72)
    print(f"Toplam satır: {len(df_final)}  (1 WT + {len(df_mutants)} tasarım)")
    print(f"Çıktı       : {out_csv}")

    return df_final


# ─── Ana Akış ────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="iGEM Protein Mühendisliği İş Akışı"
    )
    parser.add_argument(
        "--step", type=int, choices=[1, 2, 3],
        help="Çalıştırılacak adım (varsayılan: hepsi)"
    )
    args = parser.parse_args()

    header("iGEM İŞ AKIŞI BAŞLATILIYOR")
    print(f"  Çalışma dizini : {IGEM_DIR}")
    print(f"  Sonuç dizini   : {RESULTS_DIR}")
    print()
    print("  ADIM 1: MM-GBSA  (gmx_MMPBSA, igem ortamı)")
    print("    TPR     : 6xl2_md/md.tpr")
    print("    XTC     : 6xl2_md/md.xtc  (456 frame, her 5. → ~91 frame)")
    print("    Reseptör: Protein (grup 1)")
    print("    Ligand  : LIG/ART (grup 13)")
    print()
    print("  ADIM 2: FoldX Mutasyonlar")
    print("    PDB         : design_foldx/6XL2.pdb")
    print("    Kritik rez. : Cys112, Thr113, Ser168, Ser170 (zincir A)")
    print("    Mutasyon    : Her biri × 19 AA = 76 adet → design_001…076")
    print()
    print("  ADIM 3: Final özet CSV")
    print("    WT kontrol (6xl2) + tüm tasarımlar")
    print("    En iyi ΔΔG_stabilite'den kötüye sıralı")
    print("    Çıktı: results/igem_final_sonuclar.csv")

    t0 = time.time()

    if args.step is None or args.step == 1:
        step1_mmgbsa()
    if args.step is None or args.step == 2:
        step2_foldx()
    if args.step is None or args.step == 3:
        step3_final_csv()

    elapsed = time.time() - t0
    header("İŞ AKIŞI TAMAMLANDI")
    print(f"  Toplam süre : {elapsed/60:.1f} dakika")
    print(f"  Final CSV   : {RESULTS_DIR / 'igem_final_sonuclar.csv'}")
    print()


if __name__ == "__main__":
    main()
