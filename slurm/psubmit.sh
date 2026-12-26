#!/bin/bash
# Güvenli gönderim: kuyruk argümanları doğrulanmadan sbatch ÇAĞRILMAZ.
# Kullanım:  slurm/psubmit.sh <profil> <sbatch dosyası> [ek sbatch argümanları...]
#   slurm/psubmit.sh cpu   slurm/kill_tests.sbatch
#   slurm/psubmit.sh debug slurm/validation_array.sbatch --dependency=afterok:12345
# İş numarasını basar (--parsable), böylece zincirlemede kullanılabilir.
set -euo pipefail
[ $# -ge 2 ] || { echo "kullanım: slurm/psubmit.sh <profil> <sbatch dosyası> [ek argümanlar]" >&2; exit 64; }
prof=$1; script=$2; shift 2
[ -f "$script" ] || { echo "sbatch dosyası yok: $script" >&2; exit 66; }

# qargs başarısız olursa burada dururuz; sbatch hiç çağrılmaz.
if ! args=$(bash slurm/qargs.sh "$prof"); then
  echo "qargs.sh başarısız (profil: $prof) — iş GÖNDERİLMEDİ." >&2
  exit 78
fi
[ -n "$args" ] || { echo "qargs.sh boş argüman döndürdü — iş GÖNDERİLMEDİ." >&2; exit 78; }

echo "[psubmit] $script  <-  $args $*" >&2
# shellcheck disable=SC2086
exec sbatch --parsable $args "$@" "$script"
