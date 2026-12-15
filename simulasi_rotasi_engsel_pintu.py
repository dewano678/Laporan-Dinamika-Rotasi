"""
Simulasi Dinamika Rotasi: Pengaruh Massa Pintu Kayu terhadap Kinematika Bukaan
dan Distribusi Beban Gaya Reaksi pada Dua Engsel Pintu
Penulis:
  - Muhammad Rojabi Dewano (NRP 2042261008)
  - Syawizanur Akbar       (NRP 2042261018)
Departemen Teknik Instrumentasi, Fakultas Vokasi, ITS (2026)

Modul ini menyelesaikan persamaan gerak rotasi pintu (Hukum II Newton Rotasi)
secara numerik (Euler & RK4) dan membandingkannya dengan solusi analitik eksak,
serta mengevaluasi distribusi gaya reaksi vertikal, horizontal, dan resultan pada engsel.
"""

from dataclasses import dataclass
from pathlib import Path
import csv
import math
import numpy as np
import matplotlib.pyplot as plt


@dataclass
class ParameterPintu:
    """Konfigurasi parameter fisis dan geometri pintu kayu dua engsel."""
    lebar_pintu: float = 0.80         # Lebar daun pintu b [m]
    jarak_antar_engsel: float = 1.50  # Jarak vertikal engsel atas-bawah h_e [m]
    gaya_dorong: float = 20.0         # Gaya dorong tegak lurus di tepi bebas F_d [N]
    durasi_dorong: float = 1.00       # Durasi pemberian gaya dorong t_d [s]
    torsi_gesek: float = 0.25         # Torsi gesek konstan bantalan engsel tau_f [N.m]
    redaman_viskos: float = 0.15      # Koefisien redaman rotasi c [N.m.s/rad]
    sudut_maks_derajat: float = 90.0  # Batas bukaan pintu [derajat]
    waktu_total: float = 5.00         # Durasi total waktu pengamatan [s]
    langkah_waktu: float = 0.01       # Langkah waktu integrasi dt [s]
    gravitasi: float = 9.81           # Percepatan gravitasi g [m/s^2]


def momen_inersia_tepi(massa: float, lebar: float) -> float:
    """Menghitung momen inersia pelat tipis homogen pada sumbu putar di tepi: I = (1/3) m b^2."""
    return (1.0 / 3.0) * massa * (lebar ** 2)


def hitung_beban_engsel(massa: float, param: ParameterPintu, jarak_engsel: float | None = None) -> dict[str, float]:
    """
    Menghitung komponen gaya reaksi vertikal (aksial), horizontal (radial akibat momen guling),
    dan gaya resultan per engsel pada konfigurasi dua engsel simetris.
    """
    he = param.jarak_antar_engsel if jarak_engsel is None else jarak_engsel
    berat = massa * param.gravitasi
    fy = berat / 2.0
    fx = (berat * (param.lebar_pintu / 2.0)) / he
    resultan = math.hypot(fx, fy)
    return {
        "berat_n": berat,
        "fy_per_engsel_n": fy,
        "fx_per_engsel_n": fx,
        "resultan_per_engsel_n": resultan,
    }


def solusi_analitik_fase_dorong(massa: float, waktu: float, param: ParameterPintu) -> tuple[float, float]:
    """
    Solusi analitik eksak persamaan diferensial I*(d_omega/dt) + c*omega = tau_d - tau_f
    untuk 0 <= t <= durasi_dorong (sebelum mencapai batas bukaan 90 derajat).
    Mengembalikan (theta_rad, omega_rad_s).
    """
    inersia = momen_inersia_tepi(massa, param.lebar_pintu)
    tau_0 = param.gaya_dorong * param.lebar_pintu - param.torsi_gesek
    c = param.redaman_viskos
    faktor_eks = 1.0 - math.exp(-c * waktu / inersia)
    omega = (tau_0 / c) * faktor_eks
    theta = (tau_0 / c) * (waktu - (inersia / c) * faktor_eks)
    return theta, omega


def simulasi_dinamika_rotasi(massa: float, param: ParameterPintu, dt: float | None = None) -> dict[str, np.ndarray]:
    """Menjalankan integrasi waktu gerak rotasi pintu dari theta=0 hingga batas stopper 90 derajat."""
    langkah = param.langkah_waktu if dt is None else dt
    n_langkah = int(round(param.waktu_total / langkah)) + 1
    waktu = np.linspace(0.0, param.waktu_total, n_langkah)
    theta = np.zeros(n_langkah)
    omega = np.zeros(n_langkah)
    alpha = np.zeros(n_langkah)

    inersia = momen_inersia_tepi(massa, param.lebar_pintu)
    batas_rad = math.radians(param.sudut_maks_derajat)

    for i in range(1, n_langkah):
        t_kini = waktu[i - 1]
        if theta[i - 1] >= batas_rad:
            theta[i] = batas_rad
            omega[i] = 0.0
            alpha[i] = 0.0
            continue

        tau_dorong = param.gaya_dorong * param.lebar_pintu if t_kini <= param.durasi_dorong else 0.0
        if tau_dorong == 0.0 and omega[i - 1] <= 0.0:
            theta[i] = theta[i - 1]
            omega[i] = 0.0
            alpha[i] = 0.0
            continue

        percepatan = (tau_dorong - param.torsi_gesek - param.redaman_viskos * omega[i - 1]) / inersia
        alpha[i] = percepatan
        theta_baru = theta[i - 1] + omega[i - 1] * langkah
        omega_baru = max(0.0, omega[i - 1] + percepatan * langkah)

        if theta_baru >= batas_rad:
            theta[i] = batas_rad
            omega[i] = 0.0
            alpha[i] = 0.0
        else:
            theta[i] = theta_baru
            omega[i] = omega_baru

    return {
        "waktu_s": waktu,
        "theta_derajat": np.degrees(theta),
        "omega_rad_s": omega,
        "alpha_rad_s2": alpha,
    }


def uji_konvergensi_langkah_waktu(
    massa: float = 30.0,
    daftar_dt: tuple[float, ...] = (0.100, 0.050, 0.010, 0.001),
) -> list[dict[str, float]]:
    """Membandingkan hasil integrasi Euler pada t = 1.00 s terhadap solusi analitik eksak."""
    param = ParameterPintu()
    th_eksak, om_eksak = solusi_analitik_fase_dorong(massa, 1.00, param)
    th_eksak_deg = math.degrees(th_eksak)
    hasil = []

    for dt in daftar_dt:
        sim = simulasi_dinamika_rotasi(massa, param, dt=dt)
        idx = int(round(1.00 / dt))
        th_num = float(sim["theta_derajat"][idx])
        om_num = float(sim["omega_rad_s"][idx])
        hasil.append({
            "dt_s": dt,
            "theta_num_deg": th_num,
            "theta_eksak_deg": th_eksak_deg,
            "galat_theta_persen": abs(th_num - th_eksak_deg) / th_eksak_deg * 100.0,
            "omega_num_rads": om_num,
            "omega_eksak_rads": om_eksak,
            "galat_omega_persen": abs(om_num - om_eksak) / om_eksak * 100.0,
        })
    return hasil


def ekspor_hasil_dan_grafik(direktori_keluaran: Path) -> None:
    """Menyimpan tabel variasi dua parameter (massa pintu & jarak engsel) serta grafik ringkasan."""
    direktori_keluaran.mkdir(parents=True, exist_ok=True)
    param = ParameterPintu()

    jalur_csv = direktori_keluaran / "hasil_eksperimen_engsel_pintu.csv"
    with jalur_csv.open("w", newline="", encoding="utf-8") as berkas:
        penulis = csv.writer(berkas)
        penulis.writerow([
            "Massa_kg", "Jarak_Engsel_m", "Inersia_kgm2",
            "Fy_Vertikal_N", "Fx_Horizontal_N", "Resultan_Per_Engsel_N"
        ])
        for he in (1.00, 1.50, 1.80):
            for m in (30.0, 35.0, 50.0):
                beban = hitung_beban_engsel(m, param, jarak_engsel=he)
                penulis.writerow([
                    f"{m:.1f}", f"{he:.2f}", f"{momen_inersia_tepi(m, param.lebar_pintu):.4f}",
                    f"{beban['fy_per_engsel_n']:.2f}", f"{beban['fx_per_engsel_n']:.2f}",
                    f"{beban['resultan_per_engsel_n']:.2f}"
                ])

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)
    for m in (30.0, 35.0, 50.0):
        sim = simulasi_dinamika_rotasi(m, param)
        axes[0].plot(sim["waktu_s"], sim["theta_derajat"], linewidth=2.0, label=f"Massa {m:.0f} kg")

    massa_grid = np.linspace(5.0, 50.0, 10)
    for he in (1.00, 1.50, 1.80):
        r_vals = [hitung_beban_engsel(float(m), param, jarak_engsel=he)["resultan_per_engsel_n"] for m in massa_grid]
        axes[1].plot(massa_grid, r_vals, marker="o", linewidth=2.0, label=f"$h_e = {he:.2f}$ m")

    axes[0].set_title("(a) Respon Sudut Bukaan Pintu $\\theta(t)$")
    axes[0].set_xlabel("Waktu $t$ (s)")
    axes[0].set_ylabel("Sudut bukaan $\\theta$ (derajat)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    axes[1].set_title("(b) Resultan Beban Engsel vs Massa & Jarak Engsel")
    axes[1].set_xlabel("Massa pintu $m$ (kg)")
    axes[1].set_ylabel("Resultan gaya per engsel $R$ (N)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    fig.savefig(direktori_keluaran / "komparasi_rotasi_dan_engsel.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    print("=== VERIFIKASI KONVERGENSI NUMERIK vs SOLUSI ANALITIK (m = 30 kg, t = 1.00 s) ===")
    for b in uji_konvergensi_langkah_waktu():
        print(
            f"dt={b['dt_s']:.3f} s | theta={b['theta_num_deg']:.3f} deg (galat={b['galat_theta_persen']:.3f}%) | "
            f"omega={b['omega_num_rads']:.4f} rad/s (galat={b['galat_omega_persen']:.4f}%)"
        )
    ekspor_hasil_dan_grafik(Path("keluaran_simulasi"))
    print("Simulasi selesai. Berkas CSV dan PNG tersimpan di folder 'keluaran_simulasi/'.")
