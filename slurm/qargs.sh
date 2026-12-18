#!/bin/bash
# TRUBA ARF kuyruk argümanlarını üretir ve kuyruk kurallarına uyduğunu DOĞRULAR.
# Kullanım:  sbatch $(slurm/qargs.sh <profil>) slurm/<iş>.sbatch
#   profiller: debug (hızlı testler) | cpu (uzun CPU işleri) | smp (yüksek bellek)
# Kuyruk sınırları slurm/site.conf içindeki PNC_Q_* tablosundan okunur; yanlışsa orayı düzeltin.
set -euo pipefail
[ -f slurm/site.conf ] || { echo "slurm/site.conf yok — slurm/site.conf.example'ı kopyalayıp doldurun" >&2; exit 78; }
# shellcheck disable=SC1091
source slurm/site.conf

prof=${1:-debug}
case "$prof" in
  debug) part=${PNC_P_DEBUG:-debug}; cores=${PNC_C_DEBUG:-1};  mins=${PNC_T_DEBUG:-180} ;;
  cpu)   part=${PNC_P_CPU:-hamsi};   cores=${PNC_C_CPU:-28};   mins=${PNC_T_CPU:-720} ;;
  smp)   part=${PNC_P_SMP:-smp};     cores=${PNC_C_SMP:-4};    mins=${PNC_T_SMP:-720} ;;
  *) echo "bilinmeyen profil: $prof (debug|cpu|smp)" >&2; exit 78 ;;
esac
[ -n "${PNC_ACCOUNT:-}" ] || { echo "site.conf: PNC_ACCOUNT boş (sacctmgr show assoc user=\$USER ile bulun)" >&2; exit 78; }

# --- kuyruk kuralı doğrulaması (sessiz ret yerine net hata) ---------------------------
min_c=$(eval echo "\${PNC_MINCORES_${part}:-1}")
max_m=$(eval echo "\${PNC_MAXMIN_${part}:-}")
if [ "$cores" -lt "$min_c" ]; then
  echo "HATA: '$part' kuyruğu en az $min_c çekirdek ister, $cores istendi." >&2
  echo "      site.conf'ta PNC_C_${prof^^} değerini >= $min_c yapın ya da başka profil seçin." >&2
  exit 78
fi
if [ -n "$max_m" ] && [ "$mins" -gt "$max_m" ]; then
  echo "HATA: '$part' kuyruğunun azami süresi $max_m dk, $mins dk istendi." >&2
  echo "      site.conf'ta PNC_T_${prof^^} değerini düşürün ya da 'cpu' profilini kullanın." >&2
  exit 78
fi
printf -- "-p %s -A %s -c %s -t %s" "$part" "$PNC_ACCOUNT" "$cores" "$(printf '%02d:%02d:00' $((mins/60)) $((mins%60)))"
