# Zadanie 1. Estymacja położenia i prędkości satelity

Metody stochastyczne w sterowaniu · MATLAB

W repozytorium jest wspólny model ruchu satelity w układzie ECEF, analityczny jakobian i metoda RK4. Na tej podstawie zespół może przygotować filtry EKF i CKF. Testy dotyczą modelu i całkowania, a nie dokładności filtrów.

## Uruchomienie

Otwórz główny katalog projektu w MATLAB-ie i uruchom:

```matlab
addpath('model','tests');
test_model('model/pos_vel_data.mat')
```

Wywołanie `test_model` bez argumentu pomija porównanie RK4 z `ode113` podczas najdłuższej przerwy w pomiarach GPS.

## Podział pracy

| Część | Zakres |
| --- | --- |
| 1. [Model satelity](model/README.md) | Parametry, równania ruchu, jakobian, RK4 i [testy](tests/test_model.m) |
| 2. EKF | Predykcja EKF i wspólna dla obu filtrów korekcja pomiarem GPS |
| 3. CKF | Punkty kubaturowe i predykcja CKF |
| 4. Integracja | Wczytanie danych, uruchomienie filtrów, porównanie błędów i wykresy |

Przed porównaniem filtrów trzeba ustalić warunki początkowe `m0`, `S0` i wyjaśnić z prowadzącym, skąd wziąć prędkość odniesienia do wzoru (27). W pliku pomiarowym wszystkie prędkości dla `s=1` są zerowe.

[Treść zadania, s. 1–5](zadania_2026_01.pdf) · [Notatka do kodu](notatka_studencka.md) · [Sprawozdanie PDF](sprawozdanie/model.pdf) · [Rozdział do wspólnego sprawozdania](sprawozdanie/rozdzial_model.tex)
