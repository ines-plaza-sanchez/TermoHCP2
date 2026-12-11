#!/usr/bin/env python3
"""TermoHPC II -- Ejercicio 5: tablas, descomposicion del hueco y graficas."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt

RES = Path(__file__).resolve().parent.parent / "results"

def lee_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))

techo = lee_csv(RES / "ej5_techo.csv")
fuerte = lee_csv(RES / "ej5_fuerte.csv")
debil = lee_csv(RES / "ej5_debil.csv")

# Techo real: speedup(P) = T_techo(1) / T_techo(P)
t_techo = {int(r["p"]): float(r["t_min"]) for r in techo}
gf_techo = {int(r["p"]): float(r["gflops"]) for r in techo}
s_techo = {p: t_techo[1] / t for p, t in t_techo.items()}

# Base secuencial por modo
t_sec = {
    int(r["modo"]): float(r["t_min"])
    for r in fuerte if r["version"] == "sec"
}

lines = []
def out(s=""):
    print(s)
    lines.append(s)

out("=== 1. TECHO REAL DE LA MAQUINA (registros, float) ===")
out(f"{'P':>4} {'t_min(s)':>10} {'t_med(s)':>10} {'Speedup':>9} {'GFLOP/s':>10}")
for r in techo:
    p = int(r["p"])
    out(f"{p:4d} {float(r['t_min']):10.6f} {float(r['t_media']):10.6f} {s_techo[p]:9.2f} {gf_techo[p]:10.2f}")

for modo in (0, 1):
    out(f"\n=== 2. ESCALABILIDAD FUERTE -- MODO {modo} (base sec: t_min = {t_sec[modo]:.6f} s) ===")
    out(f"{'ver':>5} {'P':>4} {'N':>5} {'t_min(s)':>10} {'t_med(s)':>10} {'Speedup':>9} {'Efic(%)':>9}")
    sub = [r for r in fuerte if int(r["modo"]) == modo and r["version"] != "sec"]
    for r in sub:
        p = int(r["p"])
        tm = float(r["t_min"])
        sp = t_sec[modo] / tm
        ef = 100.0 * sp / p
        out(f"{r['version']:>5} {p:4d} {int(r['N']):5d} {tm:10.6f} {float(r['t_media']):10.6f} {sp:9.2f} {ef:9.1f}")

    out(f"\n--- DESCOMPOSICION DEL HUECO -- MODO {modo} ---")
    for ver in ("omp", "mpi"):
        pts = [r for r in sub if r["version"] == ver]
        if not pts:
            continue
        p_checks = sorted({max(int(r["p"]) for r in pts)} | ({12} if any(int(r["p"]) == 12 for r in pts) else set()))
        for pmax in p_checks:
            r = next(x for x in pts if int(x["p"]) == pmax)
            s_med = t_sec[modo] / float(r["t_min"])
            s_id = float(pmax)
            s_th = s_techo[pmax]
            h_tot = s_id - s_med
            h_hw = s_id - s_th
            h_pr = s_th - s_med
            pct_hw = 100.0 * h_hw / h_tot if h_tot > 0 else 0.0
            pct_pr = 100.0 * h_pr / h_tot if h_tot > 0 else 0.0
            out(f"  {ver.upper()} (P={pmax:2d}): ideal={s_id:.2f}, techo={s_th:.2f}, medido={s_med:.2f} | "
                f"hueco={h_tot:.2f} -> hardware={h_hw:.2f} ({pct_hw:.1f}%), programa={h_pr:.2f} ({pct_pr:.1f}%)")

out("\n=== 3. ESCALABILIDAD DEBIL (N(P) = 2 + round(1022 * sqrt(P))) ===")
for modo in (0, 1):
    out(f"\n--- MODO {modo} ---")
    out(f"{'ver':>5} {'P':>4} {'N':>5} {'t_min(s)':>10} {'t_med(s)':>10} {'EficDeb(%)':>11}")
    sub = [r for r in debil if int(r["modo"]) == modo]
    t1_ver = {r["version"]: float(r["t_min"]) for r in sub if int(r["p"]) == 1}
    for r in sub:
        tm = float(r["t_min"])
        ef = 100.0 * t1_ver[r["version"]] / tm
        out(f"{r['version']:>5} {int(r['p']):4d} {int(r['N']):5d} {tm:10.6f} {float(r['t_media']):10.6f} {ef:11.1f}")

(RES / "ej5_resumen.txt").write_text("\n".join(lines) + "\n")

# --- GRAFICAS ---
plt.rcParams["font.sans-serif"] = "DejaVu Sans"
p_all = sorted(t_techo.keys())

for modo, titulo in [(0, "Modo 0 (media lisa)"), (1, "Modo 1 (conductividad variable)")]:
    fig, ax = plt.subplots(figsize=(7.6, 4.6), dpi=200)
    ax.plot(p_all, p_all, "--", color="#888888", lw=1.4, label="Ideal lineal (S = P)")
    ax.plot(p_all, [s_techo[p] for p in p_all], "-^", color="#222222", lw=1.8, ms=5.5, label="Techo real CPU (registros)")
    for ver, col, mk, lbl in [("omp", "#1f5a96", "o", "OpenMP (vs sec)"), ("mpi", "#c0392b", "s", "MPI (vs sec)")]:
        pts = sorted([r for r in fuerte if int(r["modo"]) == modo and r["version"] == ver], key=lambda x: int(x["p"]))
        if pts:
            xs = [int(r["p"]) for r in pts]
            ys = [t_sec[modo] / float(r["t_min"]) for r in pts]
            ax.plot(xs, ys, f"-{mk}", color=col, lw=2.1, ms=6, label=lbl)
    ax.set_title(f"Escalabilidad fuerte -- {titulo}", fontsize=11.5, fontweight="bold")
    ax.set_xlabel("Numero de trabajadores (hilos / procesos)", fontsize=10)
    ax.set_ylabel(r"Speedup ($T_{\mathrm{sec}} / T_P$)", fontsize=10)
    ax.set_xticks(p_all)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(frameon=True, facecolor="white", loc="upper left")
    plt.tight_layout()
    plt.savefig(RES / f"ej5_fuerte_modo{modo}.png", dpi=200)
    plt.close()

fig, ax = plt.subplots(figsize=(7.6, 4.5), dpi=200)
for modo, ver, fmt, col, lbl in [
    (0, "omp", "-o", "#1f5a96", "OpenMP -- Modo 0"),
    (0, "mpi", "--s", "#5dade2", "MPI -- Modo 0"),
    (1, "omp", "-o", "#b03a2e", "OpenMP -- Modo 1"),
    (1, "mpi", "--s", "#e67e22", "MPI -- Modo 1"),
]:
    pts = sorted([r for r in fuerte if int(r["modo"]) == modo and r["version"] == ver], key=lambda x: int(x["p"]))
    if pts:
        xs = [int(r["p"]) for r in pts]
        ys = [100.0 * (t_sec[modo] / float(r["t_min"])) / int(r["p"]) for r in pts]
        ax.plot(xs, ys, fmt, color=col, lw=2.0, ms=5.5, label=lbl)
ax.axhline(100, ls=":", color="#888888", lw=1.2, label="Ideal (100 %)")
ax.set_title("Eficiencia en escalabilidad fuerte (Modo 0 vs Modo 1)", fontsize=11.5, fontweight="bold")
ax.set_xlabel("Numero de trabajadores (hilos / procesos)", fontsize=10)
ax.set_ylabel("Eficiencia (%)", fontsize=10)
ax.set_ylim(0, 115)
ax.grid(True, ls=":", alpha=0.6)
ax.legend(frameon=True, facecolor="white", loc="upper right")
plt.tight_layout()
plt.savefig(RES / "ej5_eficiencia.png", dpi=200)
plt.close()

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=200)
for idx, (modo, titulo) in enumerate([(0, "Modo 0 (liso)"), (1, "Modo 1 (Arrhenius)")]):
    ax = axes[idx]
    for ver, col, mk, lbl in [("omp", "#1f5a96", "o", "OpenMP"), ("mpi", "#c0392b", "s", "MPI")]:
        pts = sorted([r for r in debil if int(r["modo"]) == modo and r["version"] == ver], key=lambda x: int(x["p"]))
        if pts:
            ax.plot([int(r["p"]) for r in pts], [float(r["t_min"]) for r in pts], f"-{mk}", color=col, lw=2.0, ms=6, label=lbl)
    t1_pts = [float(r["t_min"]) for r in debil if int(r["modo"]) == modo and r["version"] == "omp" and int(r["p"]) == 1]
    if t1_pts:
        ax.axhline(t1_pts[0], ls="--", color="#888888", lw=1.3, label="Ideal debil (T cte)")
    ax.set_title(f"Escalabilidad debil -- {titulo}", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Trabajadores P (N crece como sqrt(P))", fontsize=9.5)
    ax.set_ylabel("Tiempo minimo (s)", fontsize=9.5)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(frameon=True, facecolor="white", loc="upper left")
plt.tight_layout()
plt.savefig(RES / "ej5_debil.png", dpi=200)
plt.close()
print("\n>> Resumen y graficas guardados en results/")
