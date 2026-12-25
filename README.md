# B_kal + S_kal GNSS LogWin Filter

🌐 **Language / Dil:** [English](#-english) | [Türkçe](#-türkçe)

---

<a name="-english"></a>
## 🇬🇧 English

A user-friendly **QGIS Processing plugin** for GNSS time-series filtering, RINEX positioning, Static PPP, and **Basar-Kalman (`B_opt` & `B_kal 0-K`)** carrier-phase ambiguity search-space reduction.

Instead of switching between external scripts and GIS software, you can clean noisy GNSS trajectories, process raw RINEX files, and detect spatial outliers in crowdsourced datasets directly inside QGIS.

### 📦 Installation

**Option 1: QGIS Plugin Manager (Recommended)**
1. Open **QGIS**.
2. Go to **Plugins → Manage and Install Plugins...**
3. Search for **`B_kal + S_kal GNSS LogWin Filter`**.
4. Click **Install Plugin**.

**Option 2: Install from ZIP (GitHub)**
1. Download the latest release `.zip` from this repository.
2. In QGIS, go to **Plugins → Manage and Install Plugins → Install from ZIP**.
3. Select the downloaded `.zip` file and click **Install Plugin**.

Once installed, open the **Processing Toolbox** (`Ctrl + Alt + T`) and expand **B_kal + S_kal GNSS LogWin Filter**.

---

### 🧭 Quick Start: Which Tool Should I Use?

| Your Input Data | Recommended Algorithm | Output |
| :--- | :--- | :--- |
| Existing QGIS point/line layer (`.shp`, `.gpkg`, `.geojson`) | **1. LogWin Vector Filter** | Filtered layer with `lw_filt`, `lw_low`, `lw_high`, `is_clamped` |
| GNSS epoch table / crowdsourced CSV (`.csv`) | **2. LogWin CSV Filter** | Filtered `.csv` + optional QGIS Point layer |
| Raw RINEX observation + navigation files (`.obs` + `.nav`) | **3. LogWin RINEX to Points** | Epoch-by-epoch SPP WGS84 Point layer (LogWin-filtered) |
| Dual-frequency RINEX + IGS `.SP3` orbit/clock files | **4. SP3 + IF PPP Static Filter** | High-precision Static PPP solution + optional IGS/SINEX comparison |
| Dual-frequency RINEX 3 GPS (`C1C/L1C/C2W/L2W`) | **5. LAMBDA vs Basar-Kalman** | Benchmark layer (EPSG:4326) + candidate/speedup CSV report |

---

### 🛠️ Step-by-Step Usage Guide

#### 1. B_kal + S_kal LogWin Vector Filter
*Use when your GNSS, trajectory, or crowdsourced point data is already loaded in QGIS as a vector layer.*
1. Select your **Input Layer** (points or track vertices).
2. Choose any numeric attribute to filter (e.g., `dE`, `dN`, `dU`, `phase_res`, `latitude`, `longitude`).
3. Adjust window size (`LogWin window size`), critical scale (`c`), and damping (`alpha_log`) if needed (defaults use median `B_kal`, MAD `S_kal`, and logarithmic damping `LogWin`) and click **Run**.
* **Appended Fields:** `lw_filt` (cleaned value), `lw_low` / `lw_high` (dynamic bounds), `is_clamped` (`0` = original/clean, `1` = outlier clamped).

#### 2. B_kal + S_kal LogWin CSV Filter
*Use to clean tabular GNSS logs or crowdsourced CSVs directly without importing them into QGIS first.*

```csv
epoch,lon,lat,dE,dN,dU
1,32.73512,39.86541,0.12,-0.08,0.25
2,32.73515,39.86544,2.85,-0.09,0.28
```

1. Select the input `.csv` file and the numeric column to filter.
2. *(Optional)* Select coordinate columns (`lon`/`lat`, `easting`/`northing`, or `x`/`y`) to automatically generate a **QGIS Point Layer** alongside the filtered CSV.

#### 3. B_kal + S_kal LogWin RINEX to Points
*Use to convert raw RINEX files into filtered WGS84 points.*
* **Inputs:** RINEX Observation (`.obs`, `.rnx`, `.26o` — v2/v3/v4) + GPS Navigation (`.nav`, `.26n`, `brdc`).
* **Process:** Solves epoch-by-epoch GPS pseudorange **SPP** with Klobuchar ionospheric, Saastamoinen tropospheric, and Sagnac corrections, then outputs LogWin-filtered **WGS84 (`EPSG:4326`)** points.

#### 4. SP3 + IF PPP Static Filter (`sp3_if_ppp`)
*Use for high-precision static PPP with IGS products.*
* **Inputs:** Dual-frequency RINEX + IGS `.SP3` orbit/clock file.
* **Process:** 10th-degree Lagrange interpolation, Earth rotation, relativistic clock correction (`-2 r·v/c`, `clk_sign = +1`), IF combination, Saastamoinen troposphere + residual ZWD, MAD robust weighting, and LogWin ENU smoothing.
* **Official Reference Comparison (Optional):** Enter `Ref X, Y, Z (m)` or load a reference file (`.snx`, `.crd`, `.ssc`, `.xyz`, `.txt` — e.g., `ISTA00TUR`, `MERS00TUR`) to compute `dXYZ`, `dENU` (m/cm), and 2D/3D errors.

#### 5. B_opt + B_kal LAMBDA vs Basar-Kalman
*Use to benchmark carrier-phase ambiguity search-space reduction on dual-frequency RINEX 3 GPS (`C1C/L1C/C2W/L2W`).*
* Computes Melbourne-Wübbena wide-lane float ambiguities and compares **Classical LAMBDA** against **`B_opt`** and **`B_kal 0-K`**, outputting station geometry (`EPSG:4326`) and an optional CSV benchmark report (candidate counts, solve times in ms, speedup factors).

---

### 🌍 Real-World Example: DiDE Crowdsourced Data (Hacettepe University)

To demonstrate spatial outlier detection on real-world crowdsourced GIS data, the **LogWin Vector Filter** was tested on the **DiDE** (`temiz.hacettepe.edu.tr`) open dataset (`events.geojson`, `EPSG:4326`), which maps campus waste/recycling bins around Hacettepe University Beytepe Campus alongside scattered off-campus entries across Ankara.

**Settings Used:**
* **Algorithm:** `B_kal + S_kal LogWin Vector Filter`
* **Target Fields:** `latitude` and `longitude` (run separately)
* **Window Size:** `101` | **Critical Scale (`c`):** `1.5` | **Logarithmic Damping (`alpha_log`):** `0.15`

**Results:**
* **`is_clamped = 0`:** Preserves the core Beytepe / Ankara central cluster unchanged.
* **`is_clamped = 1`:** Automatically flags distant off-campus spatial outliers (Polatlı, Sincan/Eryaman, Pursaklar/Akyurt, Kızılcahamam) without manual bounding-box clipping.

| Raw DiDE Dataset (`events.geojson`) | Latitude Filter (`window = 101`) | Longitude Filter (`window = 101`) |
| :---: | :---: | :---: |
| <img width="300" alt="Raw DiDE Map" src="https://github.com/user-attachments/assets/35847528-6bb6-40a2-b1ed-8614b3eb6dd2" /> | <img width="300" alt="DiDE Latitude 101" src="BURAYA_YENI_LATITUDE_LINKI" /> | <img width="300" alt="DiDE Longitude 101" src="https://github.com/user-attachments/assets/6810c1cc-87c6-491b-9041-93dc4398e829" /> |

---

<a name="-türkçe"></a>
## 🇹🇷 Türkçe

GNSS zaman serisi filtreleme, RINEX konumlandırma, Statik PPP ve **Başar-Kalman (`B_opt` & `B_kal 0-K`)** taşıyıcı faz belirsizliği arama uzayı daraltma işlemleri için geliştirilmiş kullanıcı dostu bir **QGIS İşleme (Processing) eklentisidir**.

Harici kodlar ve CBS yazılımları arasında geçiş yapmadan; gürültülü GNSS izlerini temizleyebilir, ham RINEX dosyalarını işleyebilir ve kitlekaynak (crowdsourced) konumsal verilerdeki aykırı noktaları doğrudan QGIS üzerinde tespit edebilirsiniz.

### 📦 Kurulum

**Seçenek 1: QGIS Eklenti Yöneticisi (Önerilen)**
1. **QGIS**'i açın.
2. **Eklentiler → Eklentileri Yönet ve Yükle...** menüsüne girin.
3. **`B_kal + S_kal GNSS LogWin Filter`** aramasını yapın.
4. **Eklentiyi Yükle** butonuna tıklayın.

**Seçenek 2: ZIP Dosyasından Kurulum (GitHub)**
1. Bu depodan en güncel `.zip` sürümünü indirin.
2. QGIS'te **Eklentiler → Eklentileri Yönet ve Yükle → ZIP'ten Yükle** sekmesine geçin.
3. İndirdiğiniz `.zip` dosyasını seçip **Eklentiyi Yükle** deyin.

Kurulum sonrası **İşleme Araç Kutusu'nu (Processing Toolbox)** (`Ctrl + Alt + T`) açıp **B_kal + S_kal GNSS LogWin Filter** başlığını genişletin.

---

### 🧭 Hızlı Başlangıç: Hangi Aracı Kullanmalıyım?

| Elinizdeki Veri | Önerilen Algoritma | Çıktı |
| :--- | :--- | :--- |
| QGIS'te yüklü nokta/çizgi katmanı (`.shp`, `.gpkg`, `.geojson`) | **1. LogWin Vector Filter** | `lw_filt`, `lw_low`, `lw_high`, `is_clamped` eklenmiş katman |
| GNSS epok tablosu / kitlekaynak CSV (`.csv`) | **2. LogWin CSV Filter** | Filtrelenmiş `.csv` + isteğe bağlı QGIS Nokta katmanı |
| Ham RINEX gözlem + navigasyon dosyaları (`.obs` + `.nav`) | **3. LogWin RINEX to Points** | Epok bazlı SPP WGS84 Nokta katmanı (LogWin filtreli) |
| Çift frekanslı RINEX + IGS `.SP3` yörünge/saat dosyaları | **4. SP3 + IF PPP Static Filter** | Yüksek doğruluklu Statik PPP + isteğe bağlı IGS/SINEX kıyaslaması |
| Çift frekanslı RINEX 3 GPS (`C1C/L1C/C2W/L2W`) | **5. LAMBDA vs Basar-Kalman** | Kıyaslama katmanı (EPSG:4326) + aday/hızlanma CSV raporu |

---

### 🛠️ Adım Adım Kullanım Kılavuzu

#### 1. B_kal + S_kal LogWin Vector Filter
*GNSS, iz (trajectory) veya kitlekaynak nokta veriniz QGIS'te vektör katman olarak yüklüyse bu aracı kullanın.*
1. **Girdi Katmanı (Input Layer):** Vektör katmanınızı seçin.
2. **Hedef Alan:** Filtrelemek istediğiniz sayısal sütunu seçin (örn. `dE`, `dN`, `dU`, `phase_res`, `latitude`, `longitude`).
3. Gerekirse pencere boyutu (`LogWin window size`), kritik ölçek (`c`) ve sönümleme (`alpha_log`) ayarlarını düzenleyip **Çalıştır (Run)** deyin (varsayılan ayarlar medyan `B_kal`, MAD `S_kal` ve logaritmik sönümleme `LogWin` kullanır).
* **Eklenen Sütunlar:** `lw_filt` (temizlenmiş değer), `lw_low` / `lw_high` (dinamik sınırlar), `is_clamped` (`0` = orijinal/temiz, `1` = aykırı değer/kırpıldı).

#### 2. B_kal + S_kal LogWin CSV Filter
*Tablo formatındaki GNSS kayıtlarını veya kitlekaynak (crowdsourced) CSV dosyalarını doğrudan temizlemek için kullanın.*
1. Girdi `.csv` dosyasını ve filtrelenecek sayısal sütunu seçin.
2. *(İsteğe bağlı)* Koordinat sütunlarını (`lon`/`lat`, `easting`/`northing` veya `x`/`y`) belirterek filtrelenmiş CSV ile birlikte otomatik bir **QGIS Nokta Katmanı** oluşturun.

#### 3. B_kal + S_kal LogWin RINEX to Points
*Ham RINEX dosyalarını doğrudan filtrelenmiş WGS84 noktalarına dönüştürmek için kullanın.*
* **Girdiler:** RINEX Gözlem (`.obs`, `.rnx`, `.26o` — v2/v3/v4) + GPS Navigasyon (`.nav`, `.26n`, `brdc`).
* **İşlem:** Klobuchar iyonosfer, Saastamoinen troposfer ve Sagnac düzeltmeleriyle epok bazlı **SPP** çözer ve LogWin ile temizlenmiş **WGS84 (`EPSG:4326`)** nokta katmanı üretir.

#### 4. SP3 + IF PPP Static Filter (`sp3_if_ppp`)
*IGS hassas yörünge/saat ürünleriyle yüksek doğruluklu statik PPP çözümü için kullanın.*
* **Girdiler:** Çift frekanslı RINEX + IGS `.SP3` dosyası.
* **İşlem:** 10. derece Lagrange enterpolasyonu, Dünya dönüklüğü, rölativistik saat düzeltmesi (`-2 r·v/c`, `clk_sign = +1`), İyonosfer-Serbest (IF) kombinasyon, Saastamoinen troposfer + artık ZWD kestirimi, MAD robust ağırlıklandırma ve LogWin ENU yumuşatma uygular.
* **Resmi Referans Kıyaslaması (İsteğe Bağlı):** `Ref X, Y, Z (m)` değerlerini girerek veya `.snx`, `.crd`, `.ssc`, `.xyz`, `.txt` dosyası (örn. `ISTA00TUR`, `MERS00TUR`) yükleyerek `dXYZ`, `dENU` (m/cm) ve 2B/3B hata raporlarını doğrudan alabilirsiniz.

#### 5. B_opt + B_kal LAMBDA vs Basar-Kalman
*Çift frekanslı RINEX 3 GPS verisinde (`C1C/L1C/C2W/L2W`) faz belirsizliği arama uzayı daraltma performansını kıyaslamak için kullanın.*
* Melbourne-Wübbena geniş şerit (wide-lane) reel belirsizliklerini hesaplar; **Klasik LAMBDA** ile **`B_opt`** ve **`B_kal 0-K`** yöntemlerini aday sayısı, çözüm süresi (ms) ve hızlanma katsayısı açısından karşılaştırarak QGIS katmanı (`EPSG:4326`) ve isteğe bağlı CSV raporu üretir.

---

### 🌍 Gerçek Veri Örneği: DiDE Kitlekaynak Verisi (Hacettepe Üniversitesi)

Eklentinin gerçek kitlekaynak (crowdsourced) CBS verilerindeki performansını göstermek için **LogWin Vector Filter**, Hacettepe Üniversitesi Beytepe Kampüsü çevresindeki çöp/geri dönüşüm kutularını içeren **DiDE** (`temiz.hacettepe.edu.tr`) açık veri seti (`events.geojson`, `EPSG:4326`) üzerinde test edilmiştir.

**Kullanılan Parametreler:**
* **Algoritma:** `B_kal + S_kal LogWin Vector Filter`
* **Hedef Alanlar:** `latitude` ve `longitude` (ayrı ayrı çalıştırılmıştır)
* **Pencere Boyutu:** `101` | **Kritik Ölçek (`c`):** `1.5` | **Logaritmik Sönümleme (`alpha_log`):** `0.15`

**Sonuçlar:**
* **`is_clamped = 0`:** Beytepe ve Ankara merkez ana kümesi orijinal haliyle korunmuştur.
* **`is_clamped = 1`:** Polatlı, Sincan/Eryaman, Pursaklar/Akyurt ve Kızılcahamam gibi kampüs dışı uzak aykırı noktalar manuel sınır çizmeden otomatik olarak tespit edilmiştir.

| Ham DiDE Verisi (`events.geojson`) | Enlem Filtresi (`window = 101`) | Boylam Filtresi (`window = 101`) |
| :---: | :---: | :---: |
| <img width="300" alt="Ham DiDE Haritası" src="<img width="855" height="601" alt="Ekran görüntüsü 2026-12-25 225452" src="https://github.com/user-attachments/assets/bf611cf4-6450-436b-a5b0-0ce76edb7950" />
 /> | <img width="300" alt="DiDE Enlem 101" src="<img width="674" height="667" alt="Ekran görüntüsü 2026-12-25 222539" src="https://github.com/user-attachments/assets/996bdcf0-f030-4055-9465-33a7d6ef77df" />
" /> | <img width="300" alt="DiDE Boylam 101" src="<img width="1230" height="858" alt="Ekran görüntüsü 2026-12-25 224155" src="https://github.com/user-attachments/assets/3f00deb0-1a05-40c6-bc7f-b611ba997e32" />
" /> |

---

## 📚 References / Kaynakça

Theoretical background on noise structures in prime number distributions, $1/f$ spectral behavior, and their connection to time measurement and signal processing:

* Wolf, M. (1997). *1/f noise in the distribution of prime numbers*. Physica A: Statistical Mechanics and its Applications, 241, 493–499.
* Planat, M. (2001). *1/f noise, the measurement of time and number theory*. Fluctuation and Noise Letters, 1(01), R65–R79. https://doi.org/10.1142/S0219477501000135
* Planat, M., Rosu, H. C., & Perrine, S. (2002). *Ramanujan sums for signal processing of low-frequency noise*. Physical Review E.

---

## 📄 License / Lisans

GNU General Public License v3.0 (**GPL-3.0**)
