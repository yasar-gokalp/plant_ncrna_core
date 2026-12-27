#!/bin/bash
# preflight.sh — depoyu başkasına (hocaya, TRUBA'ya) vermeden önceki kontrol listesi.
#
# Veri GEREKTİRMEZ: temiz bir klonda da koşar, çünkü asıl amacı "hoca klonlayıp koşarsa
# patlar mı" sorusunu cevaplamak. Veri gerektiren tek adım --smoke ile açılır.
#
# Kullanım:
#   bash scripts/preflight.sh            # veri gerektirmeyen kontroller
#   bash scripts/preflight.sh --smoke    # + veri varsa v_crossspecies duman testi
#
# Yorumlayıcı: $PY varsa o, yoksa ./.venv/bin/python3, yoksa python3. HANGİSİ olduğunu en başta
# yazar — yanlış yorumlayıcıyla koşmak, kontrollerin sessizce atlanmasına yol açar.
#
# Çıkış kodu: 0 hepsi geçti, 1 en az bir KALDI. UYARI'lar çıkış kodunu değiştirmez.
set -uo pipefail
cd "$(dirname "$0")/.."
if [ -z "${PY:-}" ]; then
  if [ -x ./.venv/bin/python3 ]; then PY=./.venv/bin/python3
  elif [ -x ./venv/bin/python3 ]; then PY=./venv/bin/python3
  else PY=python3; fi
fi
SMOKE=0; [ "${1:-}" = "--smoke" ] && SMOKE=1
fail=0; warn=0
ok()   { printf '  \033[32mGEÇTİ\033[0m  %s\n' "$1"; }
no()   { printf '  \033[31mKALDI\033[0m  %s\n' "$1"; fail=$((fail+1)); }
uyar() { printf '  \033[33mUYARI\033[0m  %s\n' "$1"; warn=$((warn+1)); }
baslik() { printf '\n== %s\n' "$1"; }

baslik "0. Yorumlayıcı ve ortam"
if ! $PY -c 'import sys' >/dev/null 2>&1; then
  no "PY çalıştırılamıyor (PY='$PY')"
else
  ok "$PY — Python $($PY -c 'import sys;print(sys.version.split()[0])')"
  # env.sh'ın iş başlangıcında aradığı paketlerin aynısı: biri eksikse bu depoda hiçbir şey koşmaz
  eksik=$($PY - <<'PYEOF'
import importlib.util as u
print(" ".join(m for m in ("numpy", "pandas", "scipy", "sklearn", "Bio") if u.find_spec(m) is None))
PYEOF
)
  if [ -z "$eksik" ]; then ok "çekirdek paketler kurulu (numpy, pandas, scipy, sklearn, Bio)"
  else
    no "çekirdek paket eksik: $eksik — bu yorumlayıcıyla deponun hiçbir betiği koşmaz."
    printf '         Ortamı seçin:  PY=.venv/bin/python3 bash scripts/preflight.sh\n'
    printf '         ya da TRUBA'"'"'da:  PY=$HOME/envs/pnc/bin/python bash scripts/preflight.sh\n'
  fi
fi

baslik "1. Kabuk sözdizimi (.sh, .sbatch)"
n=0; bad=0
for f in $(git ls-files '*.sh' '*.sbatch'); do
  n=$((n+1)); bash -n "$f" 2>/dev/null || { no "sözdizimi: $f"; bad=1; }
done
[ $bad -eq 0 ] && ok "$n dosya temiz"

baslik "2. Python derleme (.py)"
pyfiles=$(git ls-files '*.py')
if $PY -m compileall -q $pyfiles >/tmp/pf_compile.log 2>&1; then
  ok "$(echo "$pyfiles" | wc -l) dosya derlendi"
else
  no "derleme hatası:"; head -5 /tmp/pf_compile.log | sed 's/^/        /'
fi

baslik "3. Çalıştırma bitleri"
# Kural belgelerden TÜRETİLİR: bir betik belgelerdeki kod bloklarında `bash x.sh` diye değil,
# doğrudan `x.sh` diye çağrılıyorsa git'te 100755 olmalı. Bu depoda norm 644'tür ve betikler
# `bash ...` ile çağrılır; tek istisna TRUBA.md'deki `$(slurm/psubmit.sh ...)` zinciridir.
pf3=$($PY - <<'PYEOF'
import re, subprocess

sh = set(subprocess.check_output(["git", "ls-files", "*.sh"], text=True).split())
gerekli = {}

def komutlar(metin, dosya):
    """Yalnız ``` kod blokları içindeki komut konumlarını verir (düz metindeki anma sayılmaz)."""
    icinde = False
    for ln in metin.splitlines():
        if ln.lstrip().startswith("```"):
            icinde = not icinde
            continue
        if not icinde or ln.lstrip().startswith("#"):
            continue
        for seg in re.split(r"\$\(|\|\||&&|[;`()]|\n", ln):
            kelimeler = seg.split()
            # başta VAR=deger atamalarını atla
            while kelimeler and re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", kelimeler[0]):
                kelimeler.pop(0)
            if not kelimeler:
                continue
            ilk = kelimeler[0].lstrip("./")
            if ilk in ("bash", "sh", "source", "."):
                continue                       # yorumlayıcıyla çağrılıyor: bit gerekmez
            if ilk in sh:
                gerekli.setdefault(ilk, dosya)

for doc in subprocess.check_output(["git", "ls-files", "*.md", "*.sbatch"], text=True).split():
    try: komutlar(open(doc, encoding="utf-8", errors="replace").read(), doc)
    except OSError: pass

for yol, nerede in sorted(gerekli.items()):
    mod = subprocess.check_output(["git", "ls-files", "-s", yol], text=True).split()[0]
    if mod != "100755":
        print(f"BAD {yol} git'te {mod} ama {nerede} onu bash'siz çağırıyor -> "
              f"chmod +x {yol} && git update-index --chmod=+x {yol}")
    else:
        print(f"OK {yol} 100755 ({nerede} bash'siz çağırıyor)")
if not gerekli:
    print("OK hiçbir belge betiği bash'siz çağırmıyor; çalıştırma biti gerekmiyor")
PYEOF
)
while read -r l; do
  case "$l" in
    OK\ *)  ok "${l#OK }" ;;
    BAD\ *) no "${l#BAD }" ;;
  esac
done <<< "$pf3"

baslik "4. Modül gövdesinde yan etki (pytest'i düşüren hata sınıfı)"
pf4=$($PY - <<'PYEOF'
import ast, subprocess

def modul_duzeyi(tree):
    """Fonksiyon/sınıf gövdelerine GİRMEDEN, modül düzeyinde çalışacak tüm düğümler.
    `if __name__ == "__main__":` bloğu hariç: pytest import ederken orası çalışmaz."""
    yig = list(tree.body)
    while yig:
        n = yig.pop()
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            continue
        if isinstance(n, ast.If):
            t = n.test
            if (isinstance(t, ast.Compare) and isinstance(t.left, ast.Name)
                    and t.left.id == "__name__"):
                continue
        yield n
        yig.extend(ast.iter_child_nodes(n))

out = []
for f in subprocess.check_output(["git", "ls-files", "*.py"], text=True).split():
    base = f.rsplit("/", 1)[-1]
    if not (base.startswith("test_") or base.endswith("_test.py")):
        continue                      # pytest yalnız bu adları toplar
    try:
        t = ast.parse(open(f, encoding="utf-8", errors="replace").read())
    except SyntaxError:
        continue
    for n in modul_duzeyi(t):
        if isinstance(n, ast.Call):
            nm = getattr(n.func, "id", None) or getattr(n.func, "attr", None)
            if nm in ("exit", "quit", "_exit"):
                out.append(f"{f}:{n.lineno} modül düzeyinde {nm}()")
        if isinstance(n, ast.Raise):
            nm = getattr(getattr(n.exc, "func", None), "id", None) or getattr(n.exc, "id", None)
            if nm == "SystemExit":
                out.append(f"{f}:{n.lineno} modül düzeyinde raise SystemExit")
print("\n".join(sorted(set(out))))
PYEOF
)
if [ -z "$pf4" ]; then ok "test_* dosyalarında import anında çıkış yok"
else while read -r l; do [ -n "$l" ] && no "$l (pytest toplama sırasında çalışır)"; done <<< "$pf4"; fi

baslik "5. pytest (kökten, hocanın yazacağı komut)"
if $PY -c "import pytest" 2>/dev/null; then
  if out=$($PY -m pytest -q 2>&1); then ok "$(echo "$out" | tail -1)"
  else no "pytest kaldı:"; echo "$out" | tail -6 | sed 's/^/        /'; fi
else uyar "pytest $PY ortamında kurulu değil, 5. bölüm ATLANDI ($PY -m pip install pytest)"; fi

baslik "6. Kuyruk doğrulaması (sahte sbatch; gerçek iş GÖNDERİLMEZ)"
T=$(mktemp -d); mkdir -p "$T/bin" "$T/slurm"
printf '#!/bin/bash\necho "[SAHTE sbatch] $*"\necho 99999\n' > "$T/bin/sbatch"; chmod +x "$T/bin/sbatch"
cp slurm/qargs.sh slurm/psubmit.sh "$T/slurm/"; cp slurm/site.conf.example "$T/slurm/site.conf"
sed -i 's/: "${PNC_ACCOUNT:=}"/: "${PNC_ACCOUNT:=preflight_acc}"/' "$T/slurm/site.conf"
: > "$T/slurm/kill_tests.sbatch"
qbad=0
qtest() { # qtest <beklenen_exit> <sbatch_beklenir 0|1> <profil> [env...]
  local exp=$1 expcall=$2 prof=$3; shift 3
  local out rc called
  out=$(cd "$T" && env PATH="$T/bin:$PATH" "$@" bash slurm/psubmit.sh "$prof" slurm/kill_tests.sbatch 2>&1); rc=$?
  called=$(echo "$out" | grep -c 'SAHTE sbatch')
  if [ "$rc" = "$exp" ] && [ "$called" = "$expcall" ]; then
    ok "$prof $* -> exit $rc, sbatch çağrıldı=$called"
  else
    no "$prof $* -> exit $rc (beklenen $exp), sbatch çağrıldı=$called (beklenen $expcall)"; qbad=1
  fi
}
qtest 0  1 cpu
qtest 0  1 debug
qtest 78 0 cpu PNC_C_CPU=28
qtest 78 0 cpu PNC_P_CPU=barbun PNC_C_CPU=20
qtest 0  1 cpu PNC_P_CPU=barbun PNC_C_CPU=40
qtest 78 0 cpu PNC_P_CPU=orfoz  PNC_C_CPU=60
qtest 0  1 cpu PNC_P_CPU=orfoz  PNC_C_CPU=112
qtest 78 0 yanlisprofil
rm -rf "$T"

baslik "7. Sonuç dosyalarının damgaları"
dirty=$(grep -l -- '-dirty\|-untracked' results/validation/*.csv results/kill_tests/*.csv 2>/dev/null)
if [ -z "$dirty" ]; then ok "commit'li sonuçlarda -dirty/-untracked damga yok"
else for f in $dirty; do no "$f kirli ağaçta üretilmiş satır içeriyor"; done; fi

baslik "8. Belgelerde geçen dosya yolları"
pf8=$($PY - <<'PYEOF'
import re, os, subprocess
bilinen={"audit_ozet_raporu.md","model.py","utilis.py","config.py","data_pro.py"}
seen,missing=set(),[]
for doc in ("README.md","TRUBA.md","docs/CLAIMS.md","kill_tests/README.md","evlncrnanet_audit/README.md"):
    if not os.path.exists(doc): continue
    for m in re.findall(r'`([A-Za-z0-9_][A-Za-z0-9_./-]*\.(?:py|sh|sbatch|md|ini))`', open(doc,encoding="utf-8").read()):
        if m in seen or os.path.basename(m) in bilinen: continue
        seen.add(m)
        if any(os.path.exists(c) for c in (m, os.path.join(os.path.dirname(doc), m))): continue
        if not subprocess.run(["git","ls-files","*"+os.path.basename(m)],capture_output=True,text=True).stdout.split():
            missing.append(f"{doc}: {m}")
print("\n".join(missing))
PYEOF
)
if [ -z "$pf8" ]; then ok "belgelerdeki yollar mevcut (bilinen üçüncü taraf adları hariç)"
else while read -r l; do [ -n "$l" ] && no "$l"; done <<< "$pf8"; fi

baslik "9. Paket sürümleri (requirements.lock)"
pf9=$($PY - <<'PYEOF'
import importlib.metadata as md, re, os
out=[]
if os.path.exists("requirements.lock"):
    for ln in open("requirements.lock"):
        m=re.match(r"^([A-Za-z0-9_.\-]+)==([^\s;]+)", ln.strip())
        if not m: continue
        pkg,want=m.groups()
        if pkg.lower() not in ("numpy","pandas","scipy","scikit-learn","biopython"): continue
        try: have=md.version(pkg)
        except md.PackageNotFoundError: out.append(f"{pkg}: kurulu değil (lock {want})"); continue
        if have!=want: out.append(f"{pkg}: kurulu {have}, lock {want}")
print("\n".join(out))
PYEOF
)
if [ -z "$pf9" ]; then ok "izlenen paketler lock ile aynı"
else while read -r l; do [ -n "$l" ] && uyar "$l"; done <<< "$pf9"; fi

baslik "10. Veri durumu (bilgi; eksik olması temiz klonda normaldir)"
for p in data/raw/araport11_tx.fa data/raw/Araport11.gff3 \
         data/external/evlncrna_net_plant data/external/refseq data/panel; do
  if [ -e "$p" ]; then printf '  var  %s\n' "$p"
  else printf '  yok  %s\n' "$p"; fi
done
veri_tam=1
for p in data/external/evlncrna_net_plant data/panel/helianthus/helianthus_ncrna.fa; do
  [ -e "$p" ] || veri_tam=0
done

if [ $SMOKE -eq 1 ]; then
  baslik "11. Duman testi (v_crossspecies --smoke)"
  if [ $veri_tam -eq 1 ]; then
    if out=$($PY kill_tests/validation/v_crossspecies.py --smoke 2>&1); then
      ok "duman testi koştu"; echo "$out" | tail -3 | sed 's/^/        /'
    else no "duman testi kaldı:"; echo "$out" | tail -8 | sed 's/^/        /'; fi
  else uyar "Set A ya da panel verisi yok, duman testi atlandı"; fi
fi

printf '\n== SONUÇ: '
if [ $fail -gt 0 ]; then printf '%s KALDI, %s uyarı\n' "$fail" "$warn"; exit 1; fi
if [ $warn -gt 0 ]; then
  printf 'kalan kontrol yok, ama %s UYARI var — yukarıyı okuyun\n' "$warn"
  printf '         (atlanan bir bölüm varsa bu "hepsi geçti" demek DEĞİLDİR)\n'
else printf 'hepsi geçti, uyarı yok\n'; fi
