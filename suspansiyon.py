import numpy as np
import matplotlib.pyplot as plt

# --- 1) Sistem parametreleri ---
ms = 300.0      # Govde kutlesi, aracin dortte biri (kg)
mu = 40.0       # Tekerlek kutlesi (kg)
ks = 16000.0    # Suspansiyon yay sabiti (N/m)
kt = 190000.0   # Lastik yay sabiti (N/m)
cs = 1500.0     # Amortisor sonum katsayisi (N.s/m)
h  = 0.05       # Yoldaki basamagin yuksekligi (m)

# --- 2) Durum uzayi matrisleri: x = [zs, vs, zu, vu] ---
def matrisler(cs):
    A = np.array([[0,       1,      0,             0     ],
                  [-ks/ms, -cs/ms,  ks/ms,         cs/ms ],
                  [0,       0,      0,             1     ],
                  [ks/mu,   cs/mu, -(ks + kt)/mu, -cs/mu ]])
    B = np.array([0, 0, 0, kt/mu])
    return A, B

# --- 3) Euler ileri sonlu-farklar simulasyonu ---
def euler(A, B, u, dt, T):
    N = int(round(T / dt))
    t = np.arange(N + 1) * dt
    x = np.zeros((N + 1, len(B)))          # x[0] = 0: arac duruyor
    for k in range(N):
        x[k+1] = x[k] + dt * (A @ x[k] + B * u)
    return t, x

# --- 4) Karsilastirma icin analitik cozum ---
def analitik(A, B, u, t):
    lam, V = np.linalg.eig(A)
    x_ss = -np.linalg.solve(A, B * u)      # Denge noktasi
    c = np.linalg.solve(V, -x_ss)          # x(0) = 0 kosulundan
    return x_ss + ((V * c) @ np.exp(np.outer(lam, t))).real.T

# --- 5) Kararlilik ve adim siniri ---
A, B = matrisler(cs)
lam = np.linalg.eigvals(A)
dt_max = np.min(-2 * lam.real / np.abs(lam)**2)
print("Ozdegerler:", np.round(lam, 3))
print("Denge noktasi:", np.round(-np.linalg.solve(A, B * h), 4))
print(f"Euler icin en buyuk kararli adim: {dt_max*1000:.2f} ms")

# --- 6) Ana simulasyon ---
dt, T = 0.0005, 3.0
t, x = euler(A, B, h, dt, T)
zs, vs, zu, vu = x.T
ivme = (x @ A.T + B * h)[:, 1]             # Govde ivmesi
tepe = zs.argmax()
disari = np.abs(zs - h) > 0.02 * h         # %2 bandinin disi
print(f"Tepe: {zs[tepe]*100:.2f} cm, t = {t[tepe]:.3f} s, "
      f"asim = %{(zs[tepe]/h - 1)*100:.1f}")
print(f"Yerlesme suresi (%2): {t[np.where(disari)[0][-1] + 1]:.2f} s")
print(f"En buyuk govde ivmesi: {np.abs(ivme).max():.2f} m/s^2")

# --- 7) Adim buyuklugunun hataya etkisi ---
for d in [0.0001, 0.0005, 0.001, 0.005, 0.010, 0.012]:
    td, xd = euler(A, B, h, d, T)
    hata = np.abs(xd[:, 0] - analitik(A, B, h, td)[:, 0]).max()
    print(f"dt = {d*1000:5.1f} ms -> en buyuk zs hatasi = {hata*1000:.4g} mm")

# --- 8) Sekil 1: ana sonuclar ---
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
ax[0, 0].plot(t, zs*100, label="Gövde $z_s$")
ax[0, 0].plot(t, zu*100, lw=1, label="Tekerlek $z_u$")
ax[0, 0].axhline(h*100, ls="--", color="gray", label="Yol (5 cm)")
ax[0, 0].set(title="(a) Konumlar", xlabel="Zaman (s)", ylabel="Konum (cm)")
ax[0, 1].plot(t, ivme, color="firebrick")
ax[0, 1].set(title="(b) Gövde ivmesi", xlabel="Zaman (s)", ylabel="İvme (m/s²)")
ax[1, 0].plot(zs*100, vs, color="seagreen")
ax[1, 0].plot(h*100, 0, "ko", label="Denge noktası")
ax[1, 0].set(title="(c) Gövdenin faz düzlemi", xlabel="$z_s$ (cm)", ylabel="$v_s$ (m/s)")
for d in [0.0005, 0.005, 0.010]:
    td, xd = euler(A, B, h, d, 0.6)
    ax[1, 1].plot(td, xd[:, 2]*100, lw=1.2, label=f"Δt = {d*1000:g} ms")
ax[1, 1].set(title="(d) Adım büyüklüğünün etkisi (tekerlek)", xlabel="Zaman (s)",
             ylabel="$z_u$ (cm)", ylim=(-5, 15))
for a in ax.flat:
    a.grid(alpha=0.3)
for a in (ax[0, 0], ax[1, 0], ax[1, 1]):
    a.legend(fontsize=8)
fig.tight_layout()
fig.savefig("sekil1.png", dpi=170)

# --- 9) Sekil 2: amortisorun etkisi ---
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
for c in [500, 1500, 4000]:
    Ac, Bc = matrisler(c)
    tc, xc = euler(Ac, Bc, h, 0.0001, T)
    ac = (xc @ Ac.T + Bc * h)[:, 1]
    print(f"cs = {c}: asim = %{(xc[:, 0].max()/h - 1)*100:.1f}, "
          f"en buyuk ivme = {np.abs(ac).max():.2f} m/s^2")
    ax[0].plot(tc, xc[:, 0]*100, label=f"$c_s$ = {c} N·s/m")
    ax[1].plot(tc, ac, label=f"$c_s$ = {c} N·s/m")
ax[0].set(title="(a) Gövde konumu", xlabel="Zaman (s)", ylabel="$z_s$ (cm)")
ax[1].set(title="(b) Gövde ivmesi (ilk 0,5 s)", xlabel="Zaman (s)",
          ylabel="İvme (m/s²)", xlim=(0, 0.5))
for a in ax:
    a.grid(alpha=0.3)
    a.legend(fontsize=8)
fig.tight_layout()
fig.savefig("sekil2.png", dpi=170)
