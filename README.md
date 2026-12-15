# Paper 2 — Dinamika Rotasi: Pengaruh Berat Pintu terhadap Engsel Pintu

**Judul Laporan:** Analisis Pengaruh Variasi Massa Pintu Kayu terhadap Kinematika Gerak Rotasi dan Distribusi Gaya Reaksi pada Tumpuan Dua Engsel Berbasis Simulasi Python  
**Penulis:**
- Muhammad Rojabi Dewano (NRP 2042261008)
- Syawizanur Akbar (NRP 2042261018)  
**Institusi:** Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS)

---

## 1. Daftar Berkas dalam Direktori Ini
- `template.tex` — Kode sumber lengkap laporan LaTeX.
- `Dinamika Rotasi.pdf` — laporan dalam bentuk PDF.
- `fig_rotasi_30kg.jpg` — Grafik simulasi dinamika rotasi ($\theta, \omega, \alpha$) dan beban dua engsel untuk **massa pintu 30 kg**.
- `fig_rotasi_35kg.jpg` — Grafik simulasi dinamika rotasi ($\theta, \omega, \alpha$) dan beban dua engsel untuk **massa pintu 35 kg**.
- `fig_rotasi_50kg.jpg` — Grafik simulasi dinamika rotasi ($\theta, \omega, \alpha$) dan beban dua engsel untuk **massa pintu 50 kg**.
- `fig_beban_massa.jpg` — Grafik linier pengaruh massa pintu ($5\text{--}50\text{ kg}$) terhadap beban resultan model per engsel.
- `simulasi_rotasi_engsel_pintu.py` — Program Python modular untuk mereproduksi integrasi ODE gerak rotasi, verifikasi solusi analitik eksak, tabel CSV, dan grafik variasi multi-parameter.

---

## 3. Cara Menjalankan Ulang Simulasi Python (Kriteria C — Keterulangan Hasil)
Prasyarat: Python $\ge 3.10$ beserta pustaka `numpy` dan `matplotlib`.

```bash
pip install numpy matplotlib
python simulasi_rotasi_engsel_pintu.py
```

### Keluaran yang Dihasilkan:
1. **Terminal:** Mencetak tabel uji konvergensi langkah waktu ($\Delta t = 0,100;\, 0,050;\, 0,010;\, 0,001\text{ s}$) terhadap solusi analitik eksak ODE rotasi pada $m = 30\text{ kg}$, membuktikan konvergensi linier orde satu $O(\Delta t)$.
2. **Berkas CSV:** `keluaran_simulasi/hasil_eksperimen_engsel_pintu.csv` berisi matriks hasil variasi massa pintu ($30, 35, 50\text{ kg}$) dan jarak vertikal antar-engsel ($1,00;\, 1,50;\, 1,80\text{ m}$).
3. **Berkas Grafik:** `keluaran_simulasi/komparasi_rotasi_dan_engsel.png` ($300\text{ dpi}$).

### Cara Mengubah Parameter Uji:
Buka `simulasi_rotasi_engsel_pintu.py` dan ubah atribut pada `@dataclass ParameterPintu` (baris 21–33), seperti `lebar_pintu`, `jarak_antar_engsel`, `gaya_dorong`, `torsi_gesek`, atau `langkah_waktu`, kemudian jalankan ulang skrip.
