"""
timdr_time/chronoprocess.py

Chronoproces Xi=(T,x,Gamma,phi): kontener TRZECH ODRĘBNYCH FORMALNIE
rzutow wspolnego nosnika T na obiekty natywne dla galezi TIMDR --
M/S (chronosignal.tempo/drift, TIMDR-Math-Formalism), G
(chronocongruence.make_congruence_mesh, TIMDR-Geometry-Formalism), K
(phase_sync.instantaneous_phase/interference, TIMDR-Modal-Formalism).

RZUTY MAJA ODRĘBNE TYPY I OPERATORY, ale ich formalna odrębność nie
oznacza ontologicznego odizolowania gałęzi ani braku możliwych relacji
między nimi. Każde przejście między reprezentacjami wymaga jawnego
odwzorowania i osobnej walidacji; nie wolno ani utożsamiać operatorów,
ani z góry wykluczać związku między opisywanymi procesami.
Chronoproces zachowuje delegacje do repo-siostr, a dodatkowo przyjmuje
opcjonalny pomiarowy sygnał x(T) i oblicza jego pierwszą oraz drugą
różnicę względem rzeczywistych odstępów T. To rozszerzenie jest
operatorem różnicowym na danych pomiarowych, nie nową definicją
fizycznego czasu ani mechanizmem pamięci informacji.

T (nośnik) jest wspólnym wejściem, ale jest używany inaczej w każdej
projekcji formalnej:
  - M/S czyta T jako znaczniki czasu i ROZNICZKUJE je (tempo=diff(T)).
  - G czyta T jako os "t" siatki Gamma(t,s) -- potrzebuje DODATKOWO
    domeny I (s_values), ktora nie pochodzi z T w ogole.
  - K NIE uzywa T do zdefiniowania modalnosci -- modalnosc (f,phi,A)
    jest niezalezna od T; T sluzy tylko jako punkty, w ktorych
    OCENIAMY jej faze/interferencje.
Ta niejednorodnosc jest zamierzona: metody zachowują różne typy
matematyczne i kontrakty obliczeniowe. Nie oznacza to ontologicznej
niezależności gałęzi ani zakazu budowania jawnych, sprawdzalnych mostów. Pelny opis: GIA-TIMDR/docs/theory/
TIMDR_Chronoprocess.md.

UWAGA O ZALEZNOSCIACH: ten modul wymaga TIMDR-Math-Formalism,
TIMDR-Geometry-Formalism i TIMDR-Modal-Formalism jako repo-siostry pod
tym samym katalogiem nadrzednym (patrz _bootstrap.py) -- nie jest
samodzielny i nie duplikuje ich kodu.

UWAGA O WYKONANIU: historyczna wersja bazowa byla uruchomiona przez
uzytkownika (8/8 testow). Rozszerzenie signal/x_rate/x_acceleration
oraz nowe testy dodano pozniej; ich wykonanie w lokalnym srodowisku
repozytoriow siostrzanych pozostaje do potwierdzenia. Nie traktuj
historycznego wyniku 8/8 jako wyniku testow po tej zmianie.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np

from . import _bootstrap  # noqa: F401 -- musi biec PRZED importami ponizej

try:
    from timdr_formalism.chronosignal import tempo as _tempo, drift as _drift
except ImportError as e:
    raise ImportError(
        "Nie mozna zaimportowac timdr_formalism.chronosignal. Sprawdz: (1) "
        "czy TIMDR-Math-Formalism istnieje jako repo-siostra obok "
        "TIMDR-Time-Formalism (oczekiwana sciezka wzgledna "
        "../TIMDR-Math-Formalism); (2) czy jego zaleznosci "
        "(numpy, scipy) sa zainstalowane -- patrz oryginalny wyjatek ponizej."
    ) from e

try:
    from timdr_geometry.chronocongruence import make_congruence_mesh as _make_congruence_mesh
    from timdr_geometry.weingarten import Mesh as _Mesh
except ImportError as e:
    raise ImportError(
        "Nie mozna zaimportowac timdr_geometry.chronocongruence. Sprawdz: (1) "
        "czy TIMDR-Geometry-Formalism istnieje jako repo-siostra (oczekiwana "
        "sciezka wzgledna ../TIMDR-Geometry-Formalism); (2) czy numpy jest "
        "zainstalowane -- patrz oryginalny wyjatek ponizej."
    ) from e

try:
    from timdr_modal import (
        Modality as _Modality,
        instantaneous_phase as _instantaneous_phase,
        interference as _interference,
    )
except ImportError as e:
    raise ImportError(
        "Nie mozna zaimportowac timdr_modal. Sprawdz: (1) czy "
        "TIMDR-Modal-Formalism istnieje jako repo-siostra (oczekiwana "
        "sciezka wzgledna ../TIMDR-Modal-Formalism); (2) czy numpy jest "
        "zainstalowane -- patrz oryginalny wyjatek ponizej."
    ) from e


__all__ = ["Chronoprocess"]


@dataclass
class Chronoprocess:
    """Xi=(T,x,Gamma,phi) -- patrz naglowek modulu.

    T: wspólny nośnik (np. znaczniki czasu), >= 2 punkty.
    signal: opcjonalny, rzeczywisty pomiar x(T), próbka do próbki z T.
    Projekcje mają odrębne kontrakty; relacje między nimi wymagają
    jawnych odwzorowań i walidacji, a nie założenia ontologicznej izolacji.
    """

    T: np.ndarray
    signal: np.ndarray | None = None

    def __post_init__(self) -> None:
        self.T = np.asarray(self.T, dtype=float)
        if self.T.ndim != 1:
            raise ValueError("T musi byc jednowymiarowa tablica")
        if self.T.size < 2:
            raise ValueError("Chronoproces wymaga >= 2 punktow nosnika T")
        if not np.all(np.isfinite(self.T)):
            raise ValueError("T musi zawierac wylacznie skonczone znaczniki")
        with np.errstate(over="ignore", invalid="ignore"):
            intervals = np.diff(self.T)
        if not np.all(np.isfinite(intervals)) or np.any(intervals <= 0):
            raise ValueError("T musi miec skonczone, scisle dodatnie odstepy czasu")
        if self.signal is not None:
            self.signal = np.asarray(self.signal, dtype=float)
            if self.signal.ndim != 1 or self.signal.size != self.T.size:
                raise ValueError("signal musi byc jednowymiarowy i miec tyle probek co T")
            if not np.all(np.isfinite(self.signal)):
                raise ValueError("signal musi zawierac wylacznie skonczone wartosci")

    # ------------------------------------------------------------
    # Rzut M/S -- dynamika rzeczywistego sygnalu na nosniku T
    # ------------------------------------------------------------

    def x_rate(self) -> np.ndarray:
        """Pierwsza roznica sygnalu podzielona przez rzeczywisty odstep T."""
        if self.signal is None:
            raise ValueError("x_rate wymaga podania signal przy tworzeniu Chronoprocess")
        return np.diff(self.signal) / np.diff(self.T)

    def x_acceleration(self) -> np.ndarray:
        """Zmiana predkosci sygnalu na srodkach kolejnych przedzialow T."""
        if self.signal is None:
            raise ValueError("x_acceleration wymaga podania signal przy tworzeniu Chronoprocess")
        rate = self.x_rate()
        midpoint_intervals = (self.T[2:] - self.T[:-2]) / 2.0
        return np.diff(rate) / midpoint_intervals

    # ------------------------------------------------------------
    # Rzut M/S -- tempo/drift (TIMDR-Math-Formalism.chronosignal)
    # ------------------------------------------------------------

    def x_tempo(self) -> np.ndarray:
        """tempo(T) -- bez zadnej zmiany, patrz
        timdr_formalism.chronosignal.tempo."""
        return _tempo(self.T)

    def x_drift(self, nominal_interval: float) -> np.ndarray:
        """drift(T, nominal_interval) -- bez zadnej zmiany, patrz
        timdr_formalism.chronosignal.drift."""
        return _drift(self.T, nominal_interval)

    # ------------------------------------------------------------
    # Rzut G -- kongruencja Gamma(t,s) (TIMDR-Geometry-Formalism.chronocongruence)
    # ------------------------------------------------------------

    def gamma_surface(
        self,
        gamma: Callable[[float, float], np.ndarray],
        s_values: Sequence[float],
        s_periodic: bool = False,
    ) -> _Mesh:
        """Buduje S=Gamma(TxI): self.T jest osia "t" (zawsze
        t_periodic=False -- czas sam w sobie sie nie zawija),
        s_values jest domena I. Bez zadnej zmiany, patrz
        timdr_geometry.chronocongruence.make_congruence_mesh."""
        return _make_congruence_mesh(
            gamma, t_values=self.T, s_values=s_values,
            t_periodic=False, s_periodic=s_periodic,
        )

    # ------------------------------------------------------------
    # Rzut K -- proces modalny (TIMDR-Modal-Formalism.phase_sync)
    # ------------------------------------------------------------

    def phi_phase(self, modality: _Modality) -> np.ndarray:
        """theta(T) dla podanej modalnosci, oceniona w punktach self.T.
        Modalnosc SAMA NIE pochodzi z T -- (f,phi,A) sa niezalezne od
        nosnika, to jest znany, udokumentowany ograniczony zakres
        (Axioms_K modeluje modalnosc jako stala -- patrz
        TIMDR-Modal-Formalism/README.md, sekcja 'Czego to NIE robi').
        Bez zadnej zmiany, patrz timdr_modal.instantaneous_phase."""
        return _instantaneous_phase(modality, self.T)

    def phi_interference(self, modalities: Sequence[_Modality]) -> np.ndarray:
        """I(T) -- interferencja podanych modalnosci ocenionych w
        punktach self.T. Bez zadnej zmiany, patrz
        timdr_modal.interference."""
        return _interference(modalities, self.T)
