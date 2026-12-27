from __future__ import annotations

import glob
import re
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

TC_ONSAGER = 2.269185

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "plots"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_summaries() -> list[tuple[dict, pd.DataFrame]]:
    items: list[tuple[dict, pd.DataFrame]] = []

    for path_str in sorted(glob.glob(str(DATA_DIR / "origin_summary_*.csv"))):
        path = Path(path_str)
        try:
            df = pd.read_csv(path, sep=";")
        except Exception as exc:
            print(f"[WARN] Ошибка чтения {path.name}: {exc}")
            continue
        if df.empty:
            continue
        df = df.sort_values("T").drop_duplicates(subset=["T"]).reset_index(drop=True)
        tag = str(df["tag"].iloc[0]) if "tag" in df.columns and pd.notna(df["tag"].iloc[0]) else ""
        meta = {
            "L": int(df["L"].iloc[0]),
            "st": int(df["static_configuration"].iloc[0]),
            "mcs": int(df["maxMCS"].iloc[0]),
            "tag": tag,
            "path": path,
        }
        items.append((meta, df))

    return items


def plot_relaxation() -> None:
    files = sorted(DATA_DIR.glob("T = * L = 16 MCS = 20000_st = 200_relax.dat"))
    if not files:
        print("[WARN] Нет файлов релаксации *_relax.dat")
        return

    records = []
    for p in files:
        m = re.match(r"T = ([0-9.]+) L = 16 MCS = 20000_st = 200_relax\.dat$", p.name)
        if m:
            records.append((float(m.group(1)), p))
    if not records:
        return

    records.sort(key=lambda x: x[0])
    plt.figure(figsize=(8.5, 5.0))
    for T_val, path in records:
        if T_val < TC_ONSAGER - 0.05:
            label = f"T < Tc (T={T_val:g})"
        elif T_val > TC_ONSAGER + 0.05:
            label = f"T > Tc (T={T_val:g})"
        else:
            label = f"T ≈ Tc (T={T_val:.4f})"
        df = pd.read_csv(path, sep=r"\s+")
        plt.plot(df["steps"], df["abs_m"], linewidth=1.0, label=label)

    plt.axvline(2000, color="gray", linestyle="--", linewidth=1, label="Термализация (2000 MCS)")
    plt.xlabel("MCS/s")
    plt.ylabel("|M|")
    plt.title("1. Зависимость намагниченности M(MCS/s) (L=16, maxMCS=20000)")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    out = OUT_DIR / "01_M_vs_MCS_relaxation.png"
    plt.savefig(out, dpi=200)
    plt.close()
    print(f"[OK] Saved {out}")


def plot_m_by_mcs_l16(items: list[tuple[dict, pd.DataFrame]]) -> None:
    target = (5000, 10000, 15000, 20000)
    selected = [
        (m, df) for m, df in items
        if m["L"] == 16 and m["st"] == 200 and m["tag"] == "" and m["mcs"] in target
    ]
    if not selected:
        print("[WARN] Нет данных для M(T) при L=16 и разных maxMCS")
        return

    plt.figure(figsize=(8.5, 5.0))
    for m, df in sorted(selected, key=lambda x: x[0]["mcs"]):
        plt.plot(df["T"], df["abs_M"], marker="o", markersize=3, label=f"maxMCS={m['mcs']}")
    plt.xlabel("T")
    plt.ylabel("|M|")
    plt.title("2. M(T) для L=16 при maxMCS = 5000, 10000, 15000, 20000")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    out = OUT_DIR / "02_M_vs_T_maxMCS_L16.png"
    plt.savefig(out, dpi=200)
    plt.close()
    print(f"[OK] Saved {out}")


def plot_observables_by_size(items: list[tuple[dict, pd.DataFrame]]) -> None:
    selected = [
        (m, df) for m, df in items
        if m["mcs"] == 20000 and m["st"] == 200 and m["tag"] == "" and m["L"] in (16, 32, 64)
    ]
    if not selected:
        print("[WARN] Нет данных для M(T) / Chi(T) при L=16, 32, 64")
        return

    for col, ylabel, fname, title in [
        ("abs_M", "|M|", "03_M_vs_T_L.png", "3. M(T) для L=16, 32, 64 (maxMCS=20000)"),
        ("Chi", r"$\chi(T)$", "04_Chi_vs_T_L.png", r"4. $\chi(T)$ для L=16, 32, 64 (maxMCS=20000)"),
    ]:
        plt.figure(figsize=(8.5, 5.0))
        for m, df in sorted(selected, key=lambda x: x[0]["L"]):
            plt.plot(df["T"], df[col], marker="o", markersize=3, label=f"L={m['L']}")
        plt.axvline(TC_ONSAGER, color="gray", linestyle="--", linewidth=1, label=r"$T_c \approx 2.269$")
        plt.xlabel("T")
        plt.ylabel(ylabel)
        plt.title(title)
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.tight_layout()
        out = OUT_DIR / fname
        plt.savefig(out, dpi=200)
        plt.close()
        print(f"[OK] Saved {out}")


def plot_binder_stages(items: list[tuple[dict, pd.DataFrame]]) -> None:
    stages = [
        ("b1", "05_U4_stage1_dT0.1.png", "5. Кумулянт Биндера U4(T): этап 1 (1.8..2.5, dT=0.1)"),
        ("b2", "06_U4_stage2_dT0.01.png", "6. Кумулянт Биндера U4(T): этап 2 (2.15..2.40, dT=0.01)"),
        ("b3", "07_U4_stage3_dT0.005.png", "7. Кумулянт Биндера U4(T): этап 3 (2.23..2.31, dT=0.005)"),
    ]

    found_stages = []
    for tag, fname, title in stages:
        selected = [
            (m, df) for m, df in items
            if m["mcs"] == 20000 and m["st"] == 200 and m["tag"] == tag and m["L"] in (16, 32, 64)
        ]
        if not selected:
            print(f"[WARN] Нет данных для этапа U4: {tag}")
            continue
        selected.sort(key=lambda x: x[0]["L"])
        found_stages.append((tag, selected))

        plt.figure(figsize=(8.5, 5.0))
        for m, df in selected:
            plt.plot(df["T"], df["U4"], marker="o", markersize=3, label=f"L={m['L']}")
        plt.axvline(TC_ONSAGER, color="gray", linestyle="--", linewidth=1, label=r"$T_c \approx 2.269$")
        plt.xlabel("T")
        plt.ylabel(r"$U_4(T)$")
        plt.title(title)
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.tight_layout()
        out = OUT_DIR / fname
        plt.savefig(out, dpi=200)
        plt.close()
        print(f"[OK] Saved {out}")

    if found_stages:
        fig, axes = plt.subplots(1, len(found_stages), figsize=(5.5 * len(found_stages), 4.5), squeeze=False)
        for i, (tag, selected) in enumerate(found_stages):
            ax = axes[0][i]
            for m, df in selected:
                ax.plot(df["T"], df["U4"], marker="o", markersize=2.5, label=f"L={m['L']}")
            ax.axvline(TC_ONSAGER, color="gray", linestyle="--", linewidth=1)
            ax.set_title({"b1": "Этап 1 (dT=0.1)", "b2": "Этап 2 (dT=0.01)", "b3": "Этап 3 (dT=0.005)"}[tag])
            ax.set_xlabel("T")
            ax.set_ylabel(r"$U_4(T)$")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8)
        fig.suptitle("8. Сравнение этапов сужения диапазона для кумулянта Биндера U4(T)")
        plt.tight_layout()
        out = OUT_DIR / "08_U4_stages_comparison.png"
        plt.savefig(out, dpi=200)
        plt.close()
        print(f"[OK] Saved {out}")


def main() -> None:
    items = load_summaries()
    if not items:
        print("[ERROR] В data/ не найдены файлы origin_summary_*.csv")
        return
    plot_relaxation()
    plot_m_by_mcs_l16(items)
    plot_observables_by_size(items)
    plot_binder_stages(items)
    print(f"Готово. Все графики сохранены в {OUT_DIR}")


if __name__ == "__main__":
    main()
