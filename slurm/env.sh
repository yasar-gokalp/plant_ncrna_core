#!/bin/bash
# Tüm SLURM işlerinin ortak başlangıcı. İşler bu dosyayı `source` eder.
# Ortam yolu ve TRUBA'ya özgü modül komutları burada, tek yerde ayarlanır.
set -euo pipefail

# --- 1. Ortamı etkinleştir (birini seçin) -------------------------------------------------
# a) conda ortamı (envs/environment.yml ile login düğümünde kurulmuş):
#    TRUBA'daki modül adını `module avail` ile kontrol edin (ör. miniconda/anaconda).
# module load <conda-modülü>
PNC_ENV=${PNC_ENV:-$HOME/envs/pnc}
if [ -x "$PNC_ENV/bin/python" ]; then
  export PATH="$PNC_ENV/bin:$PATH"
fi
# b) Apptainer imajı (envs/plant_ncrna_core.def): PY="apptainer exec $HOME/pnc.sif python"
export PY=${PY:-python}

# --- 2. Çevrimdışı ve iş parçacığı ayarları -------------------------------------------------
export PNC_OFFLINE=1                                  # hesaplama düğümünde ağ çağrısı yapan adım net hatayla durur
export PNC_N_JOBS=${SLURM_CPUS_PER_TASK:-1}           # joblib işleri = ayrılan çekirdek
# Her joblib işi tek iş parçacıklı BLAS kullansın (aşırı abonelik olmasın)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONHASHSEED=0                               # dict/set sırası makineler arası sabit
export MPLBACKEND=Agg

# --- 3. Repo kökünde çalış --------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-$(dirname "${BASH_SOURCE[0]}")/..}"
mkdir -p logs
echo "[env] $(date) | düğüm $(hostname) | çekirdek $PNC_N_JOBS | python $($PY -c 'import sys;print(sys.version.split()[0])')"
