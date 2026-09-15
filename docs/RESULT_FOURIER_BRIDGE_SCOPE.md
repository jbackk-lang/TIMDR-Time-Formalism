# Wynik: zakres mostu Fouriera M/S↔K na zdarzeniach `anomalia_flags`

> Streszczenie eksploracji z `PREREG_MS_K_EVENTS.md` (pełna metodologia,
> pre-rejestracja i wszystkie kroki pośrednie tam). Ten plik to sam
> wynik i wniosek, bez powtarzania metodologii.

## Wniosek

**Most Fouriera (`Δt·Δf=1/(4π)`, `timdr_time/fourier_bridge.py`) ma
potwierdzoną treść tylko dla syntetycznych impulsów gaussowskich.**
Na żadnej z przetestowanych realnych domen — sejsmika, wibracje
łożysk, dane finansowe — zdarzenia wycięte z `anomalia_flags()` nie
odtwarzają wąskości/stabilności widocznej na sygnale syntetycznym,
nawet po dodaniu filtru kształtu odsiewającego zdarzenia
nie-impulsowe.

## Wyniki liczbowe

**Kontrola pozytywna** (impuls gaussowski w szumie, 20 seedów, N=20 zdarzeń):

`ratio = (Δt·Δf)/(1/4π): min=1.233 mediana=1.326 mean=1.332 max=1.422 std=0.041`

**Realne domeny** (`k=2.0`, `window=64`, bez zmian domyślnych parametrów):

| Domena | N zdarzeń | mediana ratio | std ratio |
|---|---|---|---|
| sejsmika CLC (Ridgecrest 2019) | 11 | 3.134 | 1.260 |
| sejsmika RIO (Ridgecrest 2019) | 27 | 1.866 | 2.075 |
| łożyska CWRU normal (12 kHz) | 4 | 16.539 | 2.370 |
| łożyska CWRU ball_fault | 4 | 49.742 | 5.039 |
| łożyska CWRU outer_race | 1 | 45.276 | — (n=1) |
| łożyska CWRU inner_race | 0 | — | brak izolowanych zdarzeń |
| BTC/USD godzinowy | 0 | — | brak izolowanych zdarzeń |

**Po filtrze kształtu** (liczba przejść przez zero okna ≤2/≤4,
kalibrowana na kontroli pozytywnej PRZED zastosowaniem do realnych
danych — patrz `PREREG_MS_K_EVENTS.md` §12):

- łożyska + BTC: **0 okien** przechodzi nawet luźny próg — te domeny
  strukturalnie nie produkują zdarzeń choćby z grubsza impulsowych.
- sejsmika, próg ścisły (N=22): `mediana=1.799 std=1.569`
- sejsmika, próg luźny (N=33): `mediana=2.335 std=1.890`

Filtr zawęża rozkład sejsmiki (std spada z ~1.3–2.1 do ~1.6–1.9), ale
nie odtwarza wąskości kontroli pozytywnej (std=0.041) — nadal ok.
20–40-krotny rozstęp ratio, wciąż obecne wyniki poniżej granicy
Gabora (niemożliwe w granicy ciągłej — artefakt dyskretyzacji/brzegu
okna).

**Zweryfikowano niezależnie**: `ratio` jest z konstrukcji dokładnie
niezmiennicze względem wyboru stałej czasowej `dt` (`Δt∝dt`,
`Δf∝1/dt`, iloczyn się kasuje — potwierdzone numerycznie na tym samym
oknie z 4 różnymi `dt`, identyczny wynik do 6 miejsc po przecinku).
Różnice między domenami odzwierciedlają realny kształt zdarzenia w
przestrzeni próbek, nie artefakt jednostki czasu.

## Co to oznacza dla dalszej pracy

- Most Fouriera pozostaje poprawnym, przetestowanym wynikiem dla
  pojedynczego, idealnego modu gaussowskiego (10/10 pytest w
  `tests/test_fourier_bridge.py`) — to się nie zmienia.
- Nie jest (na razie) ogólnym narzędziem diagnostycznym dla dowolnych
  zdarzeń M/S↔K wyciętych progiem anomalii z realnych szeregów
  czasowych. Zakres tego ograniczenia dopisany explicite w
  `GIA-TIMDR/docs/theory/Axioms_K_TIMDR.md` i
  `Axioms_S_TIMDR_Signal.md`.
- Krok w stronę GS-Matrix/`Im(λ)` jako modelu predykcyjnego dla
  dyspersji pozostaje przedwczesny — nie ma tu (jeszcze) czego
  przewidywać.
- **Future work, świadomie odłożone, bez presji czasowej**: opcja 1B —
  zbudowanie/znalezienie katalogu NATURALNIE izolowanych, pojedynczych
  transjentów (np. ręcznie/algorytmicznie zweryfikowane pojedyncze
  wstąpienia fazy P w katalogu sejsmicznym, nie okna wyznaczone progiem
  2σ) jako mocniejszego testu tej samej hipotezy. Nieużyty teraz z
  braku wyraźnego sygnału, że się opłaci — nie z braku wykonalności.
