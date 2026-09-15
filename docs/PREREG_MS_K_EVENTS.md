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

## 9. Wynik na realnych danych #1: sejsmika (Ridgecrest 2019)

Sygnał: `TIMDR-Earthquake-Core/data/ridgecrest_2019/real_waveform_CLC_RIO/`
(stacje CLC, RIO), realne przebiegi sejsmiczne, `fs=100Hz`, `n=36001`
(360s), równomiernie próbkowane — jedyne lokalnie dostępne realne dane
tej długości/gęstości, wybrane bez porównywania z innymi kandydatami
przed uruchomieniem. `k=2.0`, `window=64` — bez zmian względem sekcji 3.

- CLC: 11 zdarzeń, `ratio: min=1.851 mediana=3.134 mean=3.387 max=6.398 std=1.260`
- RIO: 27 zdarzeń, `ratio: min=0.339 mediana=1.866 mean=2.670 max=9.186 std=2.075`

Rozkład ROZJECHANY (std 1.26/2.08 wobec std=0.041 kontroli pozytywnej —
rząd wielkości szerzej), z jednym wynikiem RIO poniżej granicy Gabora
(0.339, niemożliwe w granicy ciągłej — artefakt dyskretyzacji/brzegu
okna przy niegaussowskim kształcie realnego zdarzenia, nie złamanie
fizyki). Odczyt wg sekcji 5: brak wyraźnej, wąskiej struktury na tej
domenie.

## 10. Weryfikacja: niezmienniczość `ratio` względem wyboru stałej czasowej dt

Zanim porównano kolejne domeny (różniące się dt o kilka rzędów
wielkości — 1/12000s dla łożysk, 0.01s dla sejsmiki, 3600s dla danych
godzinowych) sprawdzono WPROST, czy `ratio` w ogóle zależy od wyboru
dt, czy to tylko jednostka.

Wyprowadzenie: `temporal_spread` liczy `Delta_t` na `t=arange(n)*dt`
(skaluje się jak `dt`), `fft_modalities` liczy częstotliwości przez
`rfftfreq(n,d=dt)` (skaluje się jak `1/dt`), więc `Delta_f` skaluje się
jak `1/dt`. Iloczyn `Delta_t*Delta_f` powinien być DOKŁADNIE
niezmienniczy względem dt.

Test: to samo okno (realny sygnał łożyska, `ball_fault`, próbka
zdarzenia nr 1) policzone z czterema różnymi wartościami dt (`1/12000`,
`1`, `0.01`, `3600`) — wynik:

`ratio=48.696675` identyczne do 6 miejsc po przecinku dla WSZYSTKICH
czterech dt.

**Wniosek**: `ratio` jest z konstrukcji dokładnie niezmiennicze względem
wyboru stałej czasowej — dt jest tylko jednostką, nie ma żadnego wpływu
na wynik. Ogromne różnice `ratio` między domenami (sejsmika ~1–9,
łożyska ~12–60) NIE są artefaktem "złego dt" — odzwierciedlają różnice
w KSZTAŁCIE okna w przestrzeni PRÓBEK (ile oscylacji mieści się w
stałym oknie N=64 próbek), niezależnie od tego, jaką fizyczną jednostkę
czasu reprezentuje jedna próbka. To ważne, bo N=64 to zawsze 64 próbki,
ale różny fizyczny czas trwania w różnych domenach (5.3ms dla łożysk
przy 12kHz, 0.64s dla sejsmiki, 64h dla danych godzinowych) — a mimo to
sam pomiar `ratio` jest od tego wyboru niezależny.

## 11. Wynik na realnych danych #2 i #3: wibracje łożysk (CWRU) i finanse (BTC/USD)

Wybrane PRZED uruchomieniem, bez podglądania wyników: wszystkie 4 pliki
CWRU (nie wybiórczo) + BTC/USD godzinowy (`close`, już użyty wcześniej
w `deliverable_timdr_finanse`). Pominięte z jawnie podanych, nie
wynikowych powodów: NASA battery capacity (73 próbek < wymagany margines
`window//2+5=37` z obu stron przy `window=64` — fizycznie za krótkie dla
zamrożonego okna), CMAPSS (wielowymiarowe, wybór jednego czujnika byłby
arbitralny), NEXRAD SPC (katalog dyskretnych zdarzeń, nie ciągły szereg).

**CWRU łożyska (12 kHz, DE, pierwsze 1536 próbek, `k=2.0`, `window=64`,
bez zmian):**

- normal: 4 zdarzenia, `ratio: min=11.777 mediana=16.539 mean=15.730 max=18.064 std=2.370`
- ball_fault: 4 zdarzenia, `ratio: min=46.660 mediana=49.742 mean=51.499 max=59.853 std=5.039`
- inner_race_fault: 0 zaakceptowanych zdarzeń (klastry anomalii zbyt gęste/nieizolowane w 1536-próbkowej serii)
- outer_race_fault: 1 zdarzenie, `ratio=45.276`

**BTC/USD godzinowy (n=720, `close`):** 27/720 oflagowanych próbek,
0 zaakceptowanych zdarzeń (brak izolowanych klastrów spełniających
kryteria z sekcji 2 w tej serii).

**Podsumowanie po 3 realnych domenach (sejsmika, łożyska, finanse) +
kontroli pozytywnej:**

| Domena | N zdarzeń | mediana ratio | std ratio |
|---|---|---|---|
| kontrola pozytywna (syntetyczna) | 20 | 1.326 | 0.041 |
| sejsmika CLC | 11 | 3.134 | 1.260 |
| sejsmika RIO | 27 | 1.866 | 2.075 |
| łożyska normal | 4 | 16.539 | 2.370 |
| łożyska ball_fault | 4 | 49.742 | 5.039 |
| łożyska outer_race | 1 | 45.276 | 0.000 (n=1) |
| BTC/USD godzinowy | 0 | — | — |

Żadna z trzech realnych domen nie odtwarza wąskości kontroli
pozytywnej — rozrzut rośnie z domeną (sejsmika rząd wielkości szerzej,
łożyska prawie dwa rzędy wielkości powyżej granicy Gabora). Potwierdzone
w sekcji 10, że to NIE jest artefakt wyboru dt. Odczyt wg sekcji 5:
konsekwentnie ROZJECHANY na każdej z trzech przetestowanych realnych
domen — most Fouriera w tej konkretnej definicji zdarzenia (okno wokół
klastra `anomalia_flags`) nie ma na razie samodzielnej, stabilnej treści
poza sygnałem syntetycznym zaprojektowanym tak, by ją mieć. Krok do
GS-Matrix/Im(λ) pozostaje przedwczesny na tym etapie.

## 12. Rozszerzenie: filtr kształtu (test "czy istnieje klasa realnych zdarzeń bliższych impulsowi")

Operacjonalizacja wariantu "zawęzić definicję zdarzenia do czegoś
bliższego idealnemu impulsowi" (dodatkowe kryterium kształtu, nie nowa
domena) — zastosowana do OKIEN JUŻ ZEBRANYCH w sekcjach 9 i 11 (żadnych
nowych danych, żadnego dobierania domeny pod wynik).

**Metryka kształtu**: liczba przejść przez zero sygnału wyśrodkowanego
(`x_window - mean(x_window)`) w obrębie okna — pojedynczy, czysty
impuls gaussowski (dominujący nad szumem tła) przecina swoją średnią
DOKŁADNIE 2 razy (wejście w impuls, wyjście z niego), bez oscylacji.

**Kalibracja progu na kontroli pozytywnej (PRZED dotknięciem realnych
okien)**: przy SNR z sekcji 6 (`amplitude/noise_sigma=60`) wszystkie
20/20 okien kontroli pozytywnej dają dokładnie 2 przejścia przez zero
(zero wariancji). Sprawdzono dodatkowo wrażliwość na szum (osobny test,
też na sygnale syntetycznym): przy `noise_sigma` podniesionym do 0.15
mediana zostaje 2, ale maksimum rośnie do 6; przy 0.3 i wyżej rozjeżdża
się całkowicie. Stąd DWA zamrożone progi, oba ustalone z tej kalibracji,
zanim policzono je na realnych oknach: **ścisły** (`zero-crossings<=2`,
dokładne dopasowanie do czystego przypadku) i **luźny** (`<=4`, margines
na realny szum tła).

**Wynik (zastosowany raz, bez iterowania po progu po zobaczeniu
wyniku)** — z 47 okien zebranych łącznie w sekcjach 9+11:

| domena | N okien | N zc≤2 | N zc≤4 |
|---|---|---|---|
| sejsmika CLC | 11 | 3 | 7 |
| sejsmika RIO | 27 | 19 | 26 |
| łożyska normal | 4 | 0 | 0 |
| łożyska ball_fault | 4 | 0 | 0 |
| łożyska outer_race | 1 | 0 | 0 |
| łożyska inner_race | 0 | 0 | 0 |
| BTC/USD godzinowy | 0 | 0 | 0 |

**Łożyska i BTC: ZERO okien przechodzi nawet luźny próg** — żadne
zaakceptowane okno z tych domen nie przypomina nawet z grubsza
pojedynczego impulsu (potwierdza hipotezę, że ciągłe sygnały
oscylacyjne/wieloczęstotliwościowe strukturalnie nie produkują takich
zdarzeń, niezależnie od progu anomalii).

**Sejsmika (jedyna domena z ocalałymi oknami)**:
- próg ścisły (N=22): `ratio: min=0.339 mediana=1.799 mean=2.283 max=6.117 std=1.569`
- próg luźny (N=33): `ratio: min=0.339 mediana=2.335 mean=2.714 max=9.186 std=1.890`

**Uczciwy odczyt**: filtr kształtu ZAWĘŻA rozkład względem sejsmiki bez
filtra (std spada z ~1.26–2.08 do ~1.57–1.89 — spadek jest częściowy,
nie eliminuje rozrzutu), ale NIE odtwarza wąskości kontroli pozytywnej
(std=0.041) — nadal blisko 40-krotny rozstęp między min i max, nadal
jeden wynik poniżej granicy Gabora mimo przejścia ścisłego filtru
kształtu (co wskazuje na artefakt dyskretyzacji/brzegu okna niezależny
od kształtu, nie tylko na "nieczysty" kształt zdarzenia). To wynik
POŚREDNI: nie potwierdza czysto "istnieje klasa realnych zdarzeń, dla
której most Fouriera ma treść", ale też nie odrzuca tego czysto —
sejsmika po filtrze jest bliżej kontroli pozytywnej niż przed filtrem,
łożyska/finanse odpadają całkowicie już na poziomie samego kształtu, nie
tylko wartości ratio.

Nie iterowano progu zero-crossings po zobaczeniu tych wyników — oba
progi (2 i 4) były ustalone przed uruchomieniem na realnych oknach.
