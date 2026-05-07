#!/usr/bin/env python3
"""
Step 1: MM-GBSA Serbest Bağlanma Enerjisi Hesabı
- GROMACS MD trajektörisi (md.xtc) üzerinden gmx_MMPBSA kullanır
- Protein: Grup 1 (Protein), Ligand: Grup 13 (LIG)
- Sonuçlar results/mmgbsa/ klasörüne yazılır
"""

import os
import subprocess
import sys
from pathlib import Path

os.environ["AMBERHOME"] = "/home/ege/miniconda3/envs/igem"

# ─── Yollar ───────────────────────────────────────────────────────────────────
IGEM_DIR    = Path("/home/ege/Desktop/igem")
MD_DIR      = IGEM_DIR / "6xl2_md"
RESULTS_DIR = IGEM_DIR / "results" / "mmgbsa"
CONDA_ENV   = "igem"

# gmx_MMPBSA grup numaraları (index.ndx'teki sıraya göre, 0-tabanlı)
# [ Protein ] = 1,  [ LIG ] = 13
RECEPTOR_GROUP = 1
LIGAND_GROUP   = 13

# Trajektöriden kaç karede bir analiz yapılacak (interval)
# 456 frame var, her 300 ps → toplam ~136.8 ns
# interval=5 → ~91 frame analiz edilir (hesap süresi makul)
STARTFRAME = 1
ENDFRAME   = 456
INTERVAL   = 5


def run(cmd: str, cwd: Path = None, env_name: str = None):
    """Shell komutunu çalıştırır; conda env varsa onu kullanır.
    AMBERHOME, igem ortamındaki AmberTools araçlarını bulmak için ayarlanır.
    """
    igem_prefix = "/home/ege/miniconda3/envs/igem"
    env = os.environ.copy()
    env["AMBERHOME"] = igem_prefix

    if env_name:
        full_cmd = f"conda run -n {env_name} --no-capture-output {cmd}"
    else:
        full_cmd = cmd
    print(f"\n[RUN] {cmd}")
    result = subprocess.run(full_cmd, shell=True, cwd=str(cwd) if cwd else None,
                            text=True, capture_output=False, env=env)
    if result.returncode != 0:
        print(f"[HATA] Komut başarısız: {cmd}")
        sys.exit(result.returncode)
    return result


def write_mmgbsa_input(path: Path):
    """gmx_MMPBSA .in dosyasını yazar."""
    content = f"""\
&general
  startframe = {STARTFRAME},
  endframe   = {ENDFRAME},
  interval   = {INTERVAL},
  verbose    = 2,
  keep_files = 2,
/

&gb
  igb     = 2,
  saltcon = 0.150,
/
"""
    path.write_text(content)
    print(f"[OK] MM-GBSA input dosyası yazıldı: {path}")


def write_index_group_file(path: Path):
    """
    gmx_MMPBSA -cg parametresi için grup numaralarını içeren dosya değil;
    doğrudan -cg ile komut satırından veriyoruz.
    Bu fonksiyon ndx içindeki grup listesini loglar.
    """
    ndx = MD_DIR / "index.ndx"
    groups = []
    with open(ndx) as f:
        for line in f:
            if line.startswith("["):
                groups.append(line.strip())
    print("\n[INDEX GRUPLARI]")
    for i, g in enumerate(groups):
        print(f"  {i}: {g}")


def preprocess_trajectory() -> Path:
    """
    gmx trjconv -pbc whole ile PBC sınırında bölünmüş protein zincirlerini düzeltir.
    GROMACS MD trajektöründe protein bazen periyodik sınırı aşarak iki parçaya bölünür;
    bu durum AMBER sander'da BOND enerjisinin milyonlarca kcal/mol olmasına yol açar.
    Düzeltilmiş trajektör results/mmgbsa/md_whole.xtc olarak kaydedilir.
    """
    whole_xtc = RESULTS_DIR / "md_whole.xtc"
    if whole_xtc.exists():
        print(f"[OK] PBC-düzeltilmiş trajektör zaten var: {whole_xtc}")
        return whole_xtc

    print("\n[PBC DÜZELTMESİ] gmx trjconv -pbc whole çalıştırılıyor...")
    env = os.environ.copy()
    env["AMBERHOME"] = "/home/ege/miniconda3/envs/igem"

    # printf '0\n' → Sistem grubunu seç (tüm atomlar); pbc whole ile zincirleri tam yap
    cmd = (
        f"conda run -n {CONDA_ENV} --no-capture-output bash -c "
        f"\"printf '0\\n' | gmx trjconv "
        f"-s {MD_DIR / 'md.tpr'} "
        f"-f {MD_DIR / 'md.xtc'} "
        f"-o {whole_xtc} "
        f"-pbc whole\""
    )
    print(f"[RUN] gmx trjconv -pbc whole → {whole_xtc.name}")
    result = subprocess.run(cmd, shell=True, cwd=str(RESULTS_DIR), env=env)
    if result.returncode != 0:
        print("[HATA] gmx trjconv -pbc whole başarısız")
        sys.exit(result.returncode)
    print(f"[OK] PBC-düzeltilmiş trajektör: {whole_xtc}")
    return whole_xtc


def run_mmgbsa():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # Input dosyası
    input_file = RESULTS_DIR / "mmgbsa.in"
    write_mmgbsa_input(input_file)

    # Index gruplarını göster
    write_index_group_file(RESULTS_DIR)

    # Gerekli dosyaların varlığını kontrol et
    for f in [MD_DIR / "md.tpr", MD_DIR / "md.xtc", MD_DIR / "index.ndx", MD_DIR / "topol.top"]:
        if not f.exists():
            print(f"[HATA] Dosya bulunamadı: {f}")
            sys.exit(1)

    # Trajektörü PBC bozulmasından kurtarıyor (protein zinciri sınırı aşıyorsa düzelt)
    whole_xtc = preprocess_trajectory()

    # gmx_MMPBSA komutu (-do decomposition kaldırıldı; hesap yükünü azaltır)
    cmd = (
        f"gmx_MMPBSA -O "
        f"-i {input_file} "
        f"-cs {MD_DIR / 'md.tpr'} "
        f"-ct {whole_xtc} "
        f"-ci {MD_DIR / 'index.ndx'} "
        f"-cg {RECEPTOR_GROUP} {LIGAND_GROUP} "
        f"-cp {MD_DIR / 'topol.top'} "
        f"-o {RESULTS_DIR / 'FINAL_RESULTS_MMGBSA.dat'} "
        f"-eo {RESULTS_DIR / 'FINAL_RESULTS_MMGBSA.csv'} "
        f"-prefix {RESULTS_DIR / 'mmgbsa'}"
    )

    run(cmd, cwd=RESULTS_DIR, env_name=CONDA_ENV)
    print(f"\n[TAMAMLANDI] MM-GBSA sonuçları: {RESULTS_DIR}")


def parse_results():
    """Sonuçları okur ve özet yazdırır."""
    csv_file = RESULTS_DIR / "FINAL_RESULTS_MMGBSA.csv"
    dat_file = RESULTS_DIR / "FINAL_RESULTS_MMGBSA.dat"

    if dat_file.exists():
        print("\n" + "="*60)
        print("MM-GBSA SONUÇLARI ÖZETİ")
        print("="*60)
        with open(dat_file) as f:
            for line in f:
                if any(k in line for k in ["DELTA", "Delta", "Binding", "binding",
                                            "TOTAL", "GB", "SURF", "VDW", "EEL"]):
                    print(line.rstrip())
    else:
        print(f"[UYARI] Sonuç dosyası bulunamadı: {dat_file}")


if __name__ == "__main__":
    print("=" * 60)
    print("ADIM 1: MM-GBSA Serbest Bağlanma Enerjisi Hesabı")
    print("=" * 60)
    run_mmgbsa()
    parse_results()
