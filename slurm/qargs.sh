#!/bin/bash
# TRUBA ARF kuyruk argümanlarını üretir ve kuyruk kurallarına uyduğunu DOĞRULAR.
#
# DOĞRUDAN `sbatch $(slurm/qargs.sh ...)` ŞEKLİNDE KULLANMAYIN: bu betik hata verince
# komut ikamesi boş kalır ve sbatch işi VARSAYILAN kuyruğa gönderir (sessiz hata).
# Onun yerine slurm/psubmit.sh kullanın, ya da en azından:
#     A=$(bash slurm/qargs.sh cpu) && sbatch $A slurm/<iş>.sbatch
#
# site.conf'taki değerler VARSAYILANDIR (`: "${VAR:=...}"` biçimi): ortamda ayarlı bir
# değişken geçerli kalır, yani kontrolü tek seferlik deneyebilirsiniz:
#     PNC_C_CPU=28 bash slurm/qargs.sh cpu          # -> HATA, exit 78
#     PNC_P_CPU=barbun PNC_C_CPU=40 bash slurm/qargs.sh cpu   # -> geçer
#
# Kuyruk başına İZİN VERİLEN ÇEKİRDEK DEĞERLERİ site.conf'taki PNC_CORES_<kuyruk>
# listesinden okunur. Bunlar "en az" değil, TAM değerlerdir (hamsi, barbun ve orfoz
# 22 Ara 2026'da D. Sarel tarafından TRUBA'da denendi; debug ve smp denenmedi).
set -euo pipefail
[ -f slurm/site.conf ] || { echo "slurm/site.conf yok — slurm/site.conf.example'ı kopyalayıp doldurun" >&2; exit 78; }
# shellcheck disable=SC1091
source slurm/site.conf

prof=${1:-debug}
case "$prof" in
  debug) part=${PNC_P_DEBUG:-debug}; cores=${PNC_C_DEBUG:-1};  mins=${PNC_T_DEBUG:-180} ;;
  cpu)   part=${PNC_P_CPU:-hamsi};   cores=${PNC_C_CPU:-56};   mins=${PNC_T_CPU:-720} ;;
  smp)   part=${PNC_P_SMP:-smp};     cores=${PNC_C_SMP:-4};    mins=${PNC_T_SMP:-720} ;;
  *) echo "bilinmeyen profil: $prof (debug|cpu|smp)" >&2; exit 78 ;;
esac
[ -n "${PNC_ACCOUNT:-}" ] || { echo "site.conf: PNC_ACCOUNT boş (sacctmgr show assoc user=\$USER ile bulun)" >&2; exit 78; }

allowed=$(eval echo "\${PNC_CORES_${part}:-}")
if [ -z "$allowed" ]; then
  echo "HATA: '$part' kuyruğu için izin verilen çekirdek değerleri bilinmiyor." >&2
  echo "      site.conf'a PNC_CORES_${part}=\"...\" ekleyin (sinfo -o '%P %c' ile bakın)." >&2
  exit 78
fi
ok=0; for c in $allowed; do [ "$cores" = "$c" ] && ok=1; done
if [ "$ok" -ne 1 ]; then
  echo "HATA: '$part' kuyruğu yalnız şu çekirdek değerlerini kabul ediyor: $allowed" >&2
  echo "      İstenen: $cores. site.conf'ta PNC_C_${prof^^} değerini bunlardan biri yapın." >&2
  exit 78
fi

max_m=$(eval echo "\${PNC_MAXMIN_${part}:-}")
if [ -n "$max_m" ] && [ "$mins" -gt "$max_m" ]; then
  echo "HATA: '$part' kuyruğunun azami süresi $max_m dk, $mins dk istendi." >&2
  echo "      site.conf'ta PNC_T_${prof^^} değerini düşürün ya da başka profil seçin." >&2
  exit 78
fi
printf -- "-p %s -A %s -c %s -t %s" "$part" "$PNC_ACCOUNT" "$cores" "$(printf '%02d:%02d:00' $((mins/60)) $((mins%60)))"
