# Pre-rejestracja: Δt·Δf na zdarzeniach M/S↔K

> Status: ZAMROŻONE przed dotknięciem realnych danych, 2026-09-15.
> Ustalone wspólnie z użytkownikiem w rozmowie o Chronoprocesie/GS-Matrix.
> Progi/definicje poniżej NIE będą zmieniane po zobaczeniu wyniku —
> zgodnie z protokołem anty-numerologii z `SKILL_timdr-signal-framework.md`
> (sekcja 3).

## Cel

Sprawdzić, czy `Δt·Δf` (most Fouriera M/S↔K, `timdr_time/fourier_bridge.py`)
ma sensowną, stabilną strukturę na zdarzeniach wyciętych z realnych
sygnałów M/S — jako **pierwszy, tańszy krok PRZED** pytaniem, czy
GS-Matrix (`Im(λ)` bloku `K_{M/S↔K}`) cokolwiek o tym przewiduje.

To jest eksploracja, NIE test pass/fail z góry ustalonym progiem sukcesu
— pytanie brzmi "czy jest tu w ogóle jakaś struktura do ratowania",
nie "czy przekracza próg X".

## 1. Sygnał wejściowy x(t)

Dowolny, równomiernie próbkowany szereg M/S z istniejącej domeny
(np. `E(t)` z jednego z repo-domen, albo syntetyczny sygnał przechodzący
przez ten sam pipeline co `chronosignal`). Brak specjalnego
"laboratoryjnego" sygnału na start — dane takie, jakie już istnieją.

## 2. Definicja zdarzenia M/S↔K

1. Oblicz `anomalia_flags(x, k=2.0)` (domyślny próg, `timdr_formalism.chronosignal`)
   na sygnale `x` — NIE `defekt_flags()` (skok międzypróbkowy to inny
   kształt niż wychylenie/impuls, założenie wyprowadzenia Δt·Δf=1/(4π)
   dotyczy impulsu gaussowskiego, nie skoku).
2. **Poprawka odkryta na kontroli pozytywnej (2026-09-15, PRZED realnymi
   danymi — nie retuning po realnym wyniku):** pojedynczy, szeroki impuls
   gaussowski normalnie przekracza próg `2·std` na WIELU sąsiednich
   próbkach naraz, nie na jednej. "Izolacja" oznacza więc *brak innego
   zdarzenia w oknie*, nie *brak innej oflagowanej próbki tego samego
   zdarzenia*. Implementacja: sąsiadujące flagi grupowane w skupienia
   (`_cluster_flags`), centrum zdarzenia = próbka o max `|x-mean(x)|`
   w obrębie skupienia (szczyt impulsu, nie pierwsza z brzegu flaga).
3. Dla każdego skupienia: wytnij okno `N` próbek (moc dwójki, `N=64`
   domyślnie) WYŚRODKOWANE na jego centrum.
4. Zdarzenie ODRZUCONE, jeśli:
   - okno wychodzi poza brzeg serii (brak przycinania asymetrycznego —
     przycięte okno zniekształca `temporal_spread`/`spectral_spread`),
   - w oknie znajduje się (choćby częściowo) INNE skupienie flag —
     brak izolacji, superpozycja dwóch zdarzeń łamie założenie
     pojedynczego gaussianu.

## 3. Δt, Δf — bez modyfikacji domyślnych parametrów

```python
from timdr_time.fourier_bridge import fft_modalities, temporal_spread, spectral_spread

_, delta_t = temporal_spread(x_window, dt)
modalities, _ = fft_modalities(x_window, dt, include_dc=True)
_, delta_f = spectral_spread(modalities)
```

- `include_dc=True` OBOWIĄZKOWO — zdarzenia (wychylenia w jedną stronę)
  nie są wyśrodkowane na zerze, dokładnie przypadek, przed którym
  ostrzega docstring `fft_modalities()`.
- Żadne inne domyślne parametry `fft_modalities`/`temporal_spread`/
  `spectral_spread` NIE są zmieniane — zero "dokręcania" pod wynik po
  fakcie.

## 4. Metryka

Per zdarzenie:
- `product = Δt · Δf`
- `ratio = product / (1/(4π))` (1.0 = dokładnie granica Gabora/Heisenberga;
  >1 oczekiwane dla niegaussowskiego kształtu realnego zdarzenia, bo
  `1/(4π)` to MINIMUM osiągane tylko przez czysty gaussian, nie stała
  do której wszystko musi dążyć)
- `log_ratio = log(ratio)` — dodatkowo, żeby ocenić stabilność RZĘDU
  WIELKOŚCI niezależnie od skali liniowej.

## 5. Pytanie (eksploracyjne)

Czy rozkład `ratio` (i `log_ratio`) po N zdarzeniach jest WĄSKI/stabilny
(np. skupiony w wąskim przedziale rzędów wielkości), czy rozrzucony bez
struktury (rozkład na kilka rzędów wielkości, brak skupienia)?

- Wąski, stabilny rozkład → most Fouriera ma realną treść na tych
  zdarzeniach M/S↔K, sensowne pytać dalej o GS-Matrix/`Im(λ)`.
- Rozjechany, bez struktury → GS-Matrix nie ma na czym się oprzeć w tym
  momencie; trzeba najpierw zrozumieć, czemu sam `fourier_bridge` nie
  łapie tych zdarzeń, zanim dobuduje się kolejną warstwę.

## 6. Kontrola pozytywna PRZED realnymi danymi

Syntetyczny sygnał = szum tła (np. `rng.normal(0, sigma_noise, n)`) +
POJEDYNCZY wstrzyknięty impuls gaussowski `A*exp(-(t-t0)^2/(2*sigma^2))`
w losowym miejscu (z dala od brzegów).

- `sigma` impulsu dobrane tak, żeby zmieścił się w oknie `N` próbek z
  zapasem 3–4σ w każdą stronę od `t0` (żeby nie ucinać ogona —
  `4*sigma*2 <= N*dt`, czyli `sigma <= N*dt/8`).
- Detekcja MUSI iść przez pełny pipeline: `anomalia_flags()` na
  sygnale (szum+impuls), NIE ręcznie podana lokalizacja `t0` — to
  testuje też, czy `chronosignal`/`anomalia_flags` nie psuje kształtu
  impulsu przy selekcji okna.
- Oczekiwanie: `ratio` bliskie 1 w tolerancji z `tests/test_fourier_bridge.py`
  (rzędu dziesiątek procent — dyskretna, skończona siatka FFT, nie
  granica ciągła).

## 7. Co NIE jest tu robione (jawnie, żeby nie było niedopowiedzeń)

- Nie zakładamy z góry konkretnej wartości `ratio`, przy której "test
  przechodzi" — to eksploracja struktury, nie test hipotezy z
  pre-rejestrowanym progiem sukcesu/porażki.
- Nie modyfikujemy `fourier_bridge.py` ani `chronosignal.py` w trakcie
  tego kroku — jeśli coś nie działa, to zgłoszone jako ograniczenie tej
  metody, nie po cichu naprawione przez zmianę definicji.
- `Im(λ)` z GS-Matrix NIE jest tu używane — to następny krok, dopiero
  jeśli krok 5 da sensowną strukturę.

## 8. Wynik kontroli pozytywnej (2026-09-15, PO zamrożeniu powyższego)

Uruchomiono `run_positive_control_sweep(n_seeds=20)` — 20 niezależnych
seedów, domyślne parametry (`n=512, window=64, noise_sigma=0.05,
pulse_amplitude=3.0, dt=1.0`), zero zmian w kodzie pipeline'u między
seedami. Każdy seed dał dokładnie N=1 zaakceptowane zdarzenie (impuls
zawsze poprawnie wyizolowany, zero fałszywych odrzuceń/dodatkowych
detekcji na szumie tła o sigma=0.05).

Zbiorczo (N=20 zdarzeń, po 1 z każdego seeda):
`ratio: min=1.233 mediana=1.326 mean=1.332 max=1.422 std=0.041`

Odczyt względem oczekiwania z sekcji 6 ("ratio bliskie 1, tolerancja
rzędu dziesiątek procent"): rozkład jest WĄSKI (std=0.041, rozstęp
1.233–1.422, czyli ok. 23–42% powyżej granicy Gabora, żaden wynik poza
tym przedziałem) i w deklarowanej tolerancji dyskretnej siatki FFT.
Kontrola pozytywna PRZECHODZI — pipeline (selekcja okna przez
`anomalia_flags`+klastrowanie, `temporal_spread`/`fft_modalities`/
`spectral_spread` z domyślnymi parametrami) odtwarza granicę Gabora na
syntetycznym, znanym sygnale w sposób stabilny między seedami.

To NIE jest jeszcze wynik na realnych danych — kontrola pozytywna
uzasadnia tylko, że sam pomiar działa poprawnie, zanim zostanie użyty
do sekcji 5 (pytanie eksploracyjne) na prawdziwym sygnale M/S.
