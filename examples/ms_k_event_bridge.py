"""
examples/ms_k_event_bridge.py

Implementacja pre-rejestracji z docs/PREREG_MS_K_EVENTS.md: wycina
zdarzenia M/S (okna wokol anomalia_flags()) z sygnalu x(t) i liczy na
kazdym Delta_t*Delta_f przez juz istniejacy most Fouriera
(timdr_time.fourier_bridge). Zero nowej matematyki tutaj - tylko
selekcja okien + wolanie istniejacych funkcji z domyslnymi parametrami,
dokladnie jak zamrozono w pre-rejestracji.

Uruchomienie:
    python examples/ms_k_event_bridge.py
"""
from __future__ import annotations

import sys
import os
from dataclasses import dataclass
from typing import List

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from timdr_time.fourier_bridge import fft_modalities, temporal_spread, spectral_spread  # noqa: E402
from timdr_formalism.chronosignal import anomalia_flags  # noqa: E402

GABOR_LIMIT = 1.0 / (4.0 * np.pi)


@dataclass
class EventMeasurement:
    center_idx: int
    delta_t: float
    delta_f: float
    product: float
    ratio: float
    log_ratio: float


def _cluster_flags(flags: np.ndarray) -> List[tuple]:
    """Grupuje SASIADUJACE flagi anomalii w pojedyncze zdarzenia
    (przebiegi True) - bo jeden szeroki impuls gaussowski normalnie
    przekracza prog 2*std na WIELU kolejnych probkach, nie na jednej.
    'Izolacja' w pre-rejestracji ma znaczyc 'brak INNEGO zdarzenia w
    oknie', nie 'brak innej oflagowanej probki tego samego zdarzenia' -
    ten podzial na skupienia jest tym rozroznieniem zaimplementowanym.
    Zwraca liste (start, end) polprzedzialow [start,end)."""
    idx = np.where(flags)[0]
    if idx.size == 0:
        return []
    clusters = []
    start = prev = idx[0]
    for i in idx[1:]:
        if i == prev + 1:
            prev = i
            continue
        clusters.append((int(start), int(prev) + 1))
        start = prev = i
    clusters.append((int(start), int(prev) + 1))
    return clusters


def select_event_windows(x: np.ndarray, window: int = 64, k: float = 2.0) -> List[int]:
    """Zwraca liste indeksow-centrow zdarzen spelniajacych kryteria z
    pre-rejestracji (izolacja od INNYCH zdarzen, brak wychodzenia poza
    brzeg serii). Centrum zdarzenia = probka o najwiekszym |x-mean(x)|
    w obrebie skupienia flag (szczyt impulsu), nie pierwsza z brzegu
    oflagowana probka."""
    x = np.asarray(x, dtype=float)
    n = x.size
    flags = anomalia_flags(x, k=k)
    clusters = _cluster_flags(flags)

    half = window // 2
    accepted = []
    m = x.mean()
    for (start, end) in clusters:
        local = np.abs(x[start:end] - m)
        center = start + int(np.argmax(local))

        lo, hi = center - half, center - half + window
        if lo < 0 or hi > n:
            continue  # poza brzegiem serii - odrzucone
        # inne skupienie (INNE zdarzenie) czesciowo w tym oknie -> odrzucone
        other_cluster_in_window = any(
            not (c_end <= lo or c_start >= hi) and (c_start, c_end) != (start, end)
            for c_start, c_end in clusters
        )
        if other_cluster_in_window:
            continue  # inne zdarzenie w oknie - brak izolacji, odrzucone
        accepted.append(center)
    return accepted


def measure_events(x: np.ndarray, dt: float, window: int = 64, k: float = 2.0) -> List[EventMeasurement]:
    """Dla kazdego zaakceptowanego zdarzenia liczy Delta_t*Delta_f przez
    fourier_bridge, BEZ zmiany domyslnych parametrow (include_dc=True
    ustawione jawnie, reszta domyslna, zgodnie z pre-rejestracja)."""
    x = np.asarray(x, dtype=float)
    half = window // 2
    centers = select_event_windows(x, window=window, k=k)

    results = []
    for c in centers:
        lo, hi = c - half, c - half + window
        x_window = x[lo:hi]

        _, delta_t = temporal_spread(x_window, dt)
        modalities, _ = fft_modalities(x_window, dt, include_dc=True)
        _, delta_f = spectral_spread(modalities)

        product = delta_t * delta_f
        ratio = product / GABOR_LIMIT
        log_ratio = float(np.log(ratio)) if ratio > 0 else float("nan")

        results.append(EventMeasurement(
            center_idx=c, delta_t=delta_t, delta_f=delta_f,
            product=product, ratio=ratio, log_ratio=log_ratio,
        ))
    return results


def summarize(results: List[EventMeasurement]) -> None:
    if not results:
        print("Brak zaakceptowanych zdarzen (0 izolowanych anomalii w granicach serii).")
        return
    ratios = np.array([r.ratio for r in results])
    log_ratios = np.array([r.log_ratio for r in results])
    print(f"N zdarzen zaakceptowanych: {len(results)}")
    print(f"ratio (Delta_t*Delta_f)/(1/(4*pi)): min={ratios.min():.3f} "
          f"mediana={np.median(ratios):.3f} mean={ratios.mean():.3f} "
          f"max={ratios.max():.3f} std={ratios.std():.3f}")
    print(f"log(ratio): min={log_ratios.min():.3f} mediana={np.median(log_ratios):.3f} "
          f"mean={log_ratios.mean():.3f} max={log_ratios.max():.3f} std={log_ratios.std():.3f}")


def run_positive_control(seed: int = 0, n: int = 512, window: int = 64,
                          noise_sigma: float = 0.05, pulse_amplitude: float = 3.0,
                          dt: float = 1.0) -> List[EventMeasurement]:
    """Szum tla + POJEDYNCZY wstrzykniety impuls gaussowski, wykryty
    AUTOMATYCZNIE przez anomalia_flags (nie recznie podana lokalizacja).
    sigma impulsu dobrane tak, zeby 4*sigma miescilo sie w oknie (patrz
    pre-rejestracja, sekcja 6): sigma <= window*dt/8."""
    rng = np.random.default_rng(seed)
    t = np.arange(n, dtype=float) * dt

    pulse_sigma = window * dt / 10.0  # margines pod 4*sigma z zapasem
    # t0 z dala od brzegow, zeby okno nie wypadlo poza serie
    margin = window // 2 + 5
    t0 = rng.uniform(margin * dt, (n - margin) * dt)

    noise = rng.normal(0.0, noise_sigma, n)
    pulse = pulse_amplitude * np.exp(-((t - t0) ** 2) / (2.0 * pulse_sigma ** 2))
    x = noise + pulse

    print(f"Kontrola pozytywna: n={n}, t0={t0:.1f}, pulse_sigma={pulse_sigma:.2f}, "
          f"noise_sigma={noise_sigma}, pulse_amplitude={pulse_amplitude}")
    results = measure_events(x, dt, window=window)
    summarize(results)
    return results


def run_positive_control_sweep(n_seeds: int = 20, **kwargs) -> None:
    """N=1 zdarzenie na jeden seed daje std=0 trywialnie - nie mowi nic o
    stabilnosci. Powtorzenie kontroli pozytywnej na wielu seedach daje
    faktyczny rozklad ratio, ktory mozna ocenic wedlug pre-rejestracji
    (sekcja 6: oczekiwanie rzedu dziesiatek procent od 1.0)."""
    all_ratios: List[float] = []
    for seed in range(n_seeds):
        results = run_positive_control(seed=seed, **kwargs)
        all_ratios.extend(r.ratio for r in results)

    print("\n" + "=" * 70)
    print(f"ZBIORCZO ({n_seeds} seedow)")
    print("=" * 70)
    arr = np.array(all_ratios)
    print(f"N zdarzen lacznie: {len(arr)}")
    if len(arr):
        print(f"ratio: min={arr.min():.3f} mediana={np.median(arr):.3f} "
              f"mean={arr.mean():.3f} max={arr.max():.3f} std={arr.std():.3f}")


if __name__ == "__main__":
    print("=" * 70)
    print("KROK 1: kontrola pozytywna (przed dotknieciem realnych danych)")
    print("=" * 70)
    run_positive_control_sweep(n_seeds=20)
