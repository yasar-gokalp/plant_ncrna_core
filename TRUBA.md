# TRUBA'da çalıştırma

Bu kılavuz plant_ncrna_core'u (Tool 1) TRUBA gibi SLURM kullanan bir kümede çalıştırmak içindir.
Hesaplama düğümlerinde internet yoktur: **indirme ve kurulum login düğümünde, hesaplama işlerde** yapılır.

## 1. Kurulum (login düğümü, bir kez)

```bash
git clone https://github.com/yasar-gokalp/plant_ncrna_core.git && cd plant_ncrna_core
# conda modülünün adını kontrol edin: module avail 2>&1 | grep -i conda
module load <conda-modülü>
# environment.yml'deki pip -r yolları envs/ dizinine GÖRELİDİR; conda'nın bu yolları yml'nin
# dizinine mi yoksa çağrıldığınız dizine mi göre çözdüğü sürümden sürüme değişebildiği için
# kurulumu envs/ İÇİNDEN yapın — o zaman iki durumda da doğru çözülür.
(cd envs && conda env create -p $HOME/envs/pnc -f environment.yml)
```

Conda yerine imaj tercih edilirse: `apptainer build pnc.sif envs/plant_ncrna_core.def`, sonra işlerde
`PY="apptainer exec $PWD/pnc.sif python"`.

**$HOME kotası.** `requirements.lock` torch/torchvision/torchaudio/torch-geometric pinler (~2-3 GB).
Bunları yalnız `evlncrnanet_audit/*` ve `kill_tests/audit/run_n1_paired.py` (EVlncRNA-net yeniden
eğitimi) kullanır; **bu depodan gönderilen SLURM işlerinin hiçbiri torch istemez** ve o audit
sonuçları zaten commit'lidir. $HOME kotası dar geliyorsa conda paket önbelleğini scratch'e alın
(`conda config --add pkgs_dirs $PNC_SCRATCH/conda_pkgs`) ya da Apptainer imajını tercih edin.

**Veri.** `data/raw/` repoda gelir. Türler arası panel verisi (`data/panel/`) repoda GELMEZ (`.gitignore`); `v_crossspecies.py --fetch` ile login düğümünde indirilir, kaynakları ve sha256'ları `results/validation/PROVENANCE.csv`'dedir. `data/external/` (Set A, RefSeq sorguları, EVLncRNAs) ve Pfam gibi büyük
dosyalar README'deki "Data preparation" adımlarıyla login düğümünde indirilir. Ağ isteyen betikler
(`build_set_A_groups.py`, `evlncrnanet_audit/*_audit.py`, `fetch_refseq_lnc.sh`) yalnız orada çalışır;
işlerde `PNC_OFFLINE=1` ayarlı olduğundan yanlışlıkla çağrılırlarsa net bir hatayla dururlar.

Doğrulama — **devretmeden ve koşuya başlamadan önce bunu çalıştırın**:
```bash
PY=$HOME/envs/pnc/bin/python bash scripts/preflight.sh
```
Veri gerektirmez; kabuk ve Python sözdizimini, çalıştırma bitlerini, kökten `pytest`i, kuyruk
doğrulamasını (sahte `sbatch` ile, gerçek iş gönderilmez), sonuç damgalarını ve belgelerdeki
yolları denetler. Bir kontrol kalırsa çıkış kodu sıfırdan farklıdır. Veri de hazırsa
`bash scripts/preflight.sh --smoke` duman testini de koşar.

## 2. İşler

Önce `cp slurm/site.conf.example slurm/site.conf` yapıp `PNC_ACCOUNT`, `PNC_SCRATCH` ve ortamı (`PNC_ENV`
ya da `PY`) doldurun. Bölüm, hesap, çekirdek ve süreyi `slurm/qargs.sh` verir ve `slurm/psubmit.sh` doğrulatarak gönderir;
sbatch dosyalarını düzenlemeyin. Kuyrukların kabul ettiği çekirdek değerleri `site.conf`'ta **tam liste**
olarak tutulur ("en az" değil): hamsi 56, barbun 40, orfoz 56 veya 112 (22 Ara 2026'da TRUBA'da ölçüldü).
`debug` ve `smp` çekirdek listeleri ile tüm azami süreler kümede doğrulanmadı: `sinfo -o "%P %l %c %m"` ile teyit edin. Ortak ayarlar `slurm/env.sh`'tadır: ortam yolu (`PNC_ENV`), çevrimdışı mod, iş parçacığı
sayısı (`SLURM_CPUS_PER_TASK`'tan) ve `PYTHONHASHSEED`.

| İş | Ne yapar | Kaynak (ölçülen / tahmini) |
|---|---|---|
| `ensembles.sbatch` | eşleştirme stabilitesi + v1/v2 toplulukları | 8 çekirdek, ~15-30 dk |
| `kill_tests.sbatch` | v1+v2 kill test'leri (FX hariç) | 4 çekirdek, ~1-2 sa |
| `validation_array.sbatch` | bilerek kusur ekleme simülasyonu, dizi işi | parça başına 8 çekirdek |
| `validation_merge.sbatch` | parçaları birleştirir + bağlam simülasyonu | 1 çekirdek |
| `homology_full.sbatch` | tüm Araport11'de homoloji grupları | 1 çekirdek, ~1 dk, ~3.5 GB |

Bağımlılıklarla sıralı gönderme:
```bash
# slurm/psubmit.sh kuyruk argümanlarını doğrular; doğrulama kalırsa sbatch HİÇ çağrılmaz.
# `sbatch $(slurm/qargs.sh cpu) ...` biçiminde YAZMAYIN: qargs hata verince komut ikamesi
# boş kalır ve iş sessizce VARSAYILAN kuyruğa gider.
# Parantez alt kabuk açar: bir adım kalırsa zincir durur, oturumunuz kapanmaz.
(
set -e
j1=$(slurm/psubmit.sh cpu   slurm/ensembles.sbatch)
j2=$(slurm/psubmit.sh cpu   slurm/kill_tests.sbatch       --dependency=afterok:$j1)
j3=$(slurm/psubmit.sh debug slurm/validation_array.sbatch)   # REPS=10 varsayılan, 10 parça = 100 tekrar
     slurm/psubmit.sh debug slurm/validation_merge.sbatch --dependency=afterok:$j3
)
```

## 3. Tekrarlanabilirlik

- Tüm rastgelelik tohumludur; paralel ve sıralı koşu aynı sonucu verir (her çekiliş/topluluk/tekrar kendi
  tohumunu taşır; tohum mutlak tekrar numarasına bağlıdır, dizi işinin parçalanmasına değil).
- Eşleştirmede en yakın aday sıralaması `np.argsort(..., kind="stable")` ile yapılır. Önceki sürümde
  varsayılan (kararsız) sıralama, eşit uzaklıklı adaylarda CPU'ya göre farklı negatif seçebiliyordu.
- `homology_groups` seyrek matris uygulamasıdır; özgün uygulamayla birebir aynı grupları verdiği
  `tests/test_homology.py` ile sınanır.

## 4. Kapsam dışı (bu sürümde)

- **Başka türler:** kod Araport11 anotasyonuna (GFF3 biyotipleri, AGI kimlikleri) bağlıdır; başka bir tür
  için havuz kurma ve bağlam katmanları ayrıca uyarlanmalıdır.
- **Başka tahminciler:** denetim şu an EVlncRNA-net ve dizi-bileşimi modelleri için kuruludur.
- **FX bloğu** (CNN, PlantRNA-FM): torch ve önceden indirilmiş model ister; `kill_tests/run_fx.sh` ayrı
  çalıştırılmalıdır.
