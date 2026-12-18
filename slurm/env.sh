#!/bin/bash
# Tüm SLURM işlerinin ortak başlangıcı. İşler bu dosyayı `source` eder.
# Ortam yolu ve TRUBA'ya özgü modül komutları burada, tek yerde ayarlanır.
set -euo pipefail

# --- 0. Kuyruk ayarları (slurm/site.conf) -----------------------------------------------
# site.conf git'e girmez (.gitignore); her kullanıcı kendi hesabına göre doldurur.
# Örnek: slurm/site.conf.example
if [ -f slurm/site.conf ]; then
  # shellcheck disable=SC1091
  source slurm/site.conf
fi

# --- 1. Ortamı etkinleştir ---------------------------------------------------------------
# a) conda ortamı (envs/environment.yml ile login düğümünde kurulmuş):
# module load <conda-modülü>
PNC_ENV=${PNC_ENV:-$HOME/envs/pnc}
if [ -x "$PNC_ENV/bin/python" ]; then
  export PATH="$PNC_ENV/bin:$PATH"
fi
# b) Apptainer imajı (envs/plant_ncrna_core.def):
#    site.conf içinde: PY="apptainer exec $HOME/pnc.sif python"
export PY=${PY:-python}

# --- 1b. ORTAM DOĞRULAMASI (sessiz atlamaya karşı) ---------------------------------------
# Eski sürümde $PY çalışmazsa iş sessizce devam edip her testi atlıyordu. Artık burada durur.
if ! $PY -c 'import sys' >/dev/null 2>&1; then
  echo "[env] HATA: '\$PY' çalıştırılamıyor (PY='$PY')." >&2
  echo "      Conda ortamı kurulmamış ya da Apptainer yolu ayarlanmamış." >&2
  echo "      slurm/site.conf içinde PY'yi ayarlayın (bkz. slurm/site.conf.example)." >&2
  exit 78
fi
_missing=$($PY - <<'PY'
import importlib.util as u
print(" ".join(m for m in ("numpy","pandas","scipy","sklearn","Bio") if u.find_spec(m) is None))
PY
)
if [ -n "$_missing" ]; then
  echo "[env] HATA: ortamda eksik paket(ler): $_missing" >&2
  echo "      envs/environment.yml ile kurun; hesaplama düğümünde kurulum yapılamaz." >&2
  exit 78
fi

# --- 2. Çevrimdışı ve iş parçacığı ayarları ----------------------------------------------
export PNC_OFFLINE=1                                  # hesaplama düğümünde ağ çağrısı yapan adım net hatayla durur
export PNC_N_JOBS=${SLURM_CPUS_PER_TASK:-1}           # joblib işleri = ayrılan çekirdek
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONHASHSEED=0                               # dict/set sırası makineler arası sabit
export MPLBACKEND=Agg

# --- 3. Repo kökünde çalış ----------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-$(dirname "${BASH_SOURCE[0]}")/..}"
mkdir -p logs results

# --- 4. Ağır çıktılar scratch'e ------------------------------------------------------------
# TRUBA'da $HOME kotası küçüktür; ara dosyalar scratch'e yazılır.
if [ -n "${PNC_SCRATCH:-}" ]; then
  mkdir -p "$PNC_SCRATCH/cache" "$PNC_SCRATCH/tmp"
  export PNC_CACHE_DIR="$PNC_SCRATCH/cache"
  export TMPDIR="$PNC_SCRATCH/tmp"
fi

# --- 5. Koşu kimliği (yeniden üretilebilirlik) --------------------------------------------
echo "[env] $(date '+%F %T') | düğüm $(hostname) | çekirdek $PNC_N_JOBS"
echo "[env] python $($PY -c 'import sys;print(sys.version.split()[0])') | PY='$PY'"
echo "[env] commit $(git rev-parse --short HEAD 2>/dev/null || echo '?')$(git diff --quiet 2>/dev/null || echo ' (KİRLİ AĞAÇ)')"
echo "[env] scratch=${PNC_SCRATCH:-<yok>} | TMPDIR=${TMPDIR:-<varsayılan>}"
