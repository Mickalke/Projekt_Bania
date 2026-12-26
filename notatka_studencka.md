# Notatka do modelu satelity (zadanie 1)

Numery wzorów odnoszą się do pliku `zadania_2026_01.pdf`. Czas jest w sekundach, położenie w km, prędkość w km/s.

## `model/parameters.m`, funkcja `parameters`

```matlab
p.J2 = -p.mu * (-0.1082635854e-2) * p.Re^2;
p.J3 = -p.mu * 0.2532435346e-5 * p.Re^3;
```

`p.J2` i `p.J3` zawierają już czynnik `-mu*Re^n`. W `rhs` i `get_jacob` nie wolno mnożyć przez niego drugi raz.

```matlab
p.G = [zeros(3); 4.52e-5*eye(3)];
p.Sv = (3e-3)^2 * eye(3);
```

`p.G` opisuje dyfuzję w czasie ciągłym. Nie jest kowariancją szumu dla jednego kroku, więc do równania na pochodną `S` wchodzi `p.G*p.G.'` bez mnożenia przez krok. `p.Sv` wynika z odchylenia GPS równego 3 m, czyli 0,003 km.

## `model/rhs.m`, funkcja `rhs`

Funkcja liczy dryf w układzie ECEF według wzorów (1)-(14), bez ciągu silników i oporu atmosfery. Każda kolumna `x` to jeden stan `[r; v]`, dlatego CKF może przekazać wszystkie punkty kubaturowe naraz.

```matlab
xy = f0 + f2.*(6*z2 - 1.5*d) + f3.*Z.*(10*z2 - 7.5*d);
```

Przyspieszenia grawitacyjne w osiach X i Y mają ten sam współczynnik. Wystarczy policzyć `xy` raz, a potem pomnożyć przez `X` i `Y`. Oś Z ma inny wzór, stąd osobna zmienna `az`.

## `model/get_jacob.m`, funkcja `get_jacob`

Funkcja zwraca macierz `df/dx` dla jednego stanu, wzory (19) i (28)-(46).

```matlab
B = -p.mu/r^3 * (eye(3) - 3*(q*q.')/r2) ...
    + p.J2/r^7 * (D2 - 7*q2*q.'/r2) ...
    + p.J3/r^9 * (D3 - 9*q3*q.'/r2);
```

Każdy składnik pola ma postać `q_s/r^k`. `D2` i `D3` to pochodne liczników. Człony z 3, 7 i 9 pochodzą z różniczkowania mianownika, bo `r` też zależy od położenia (wzór (37)).

## `model/rk4.m`, funkcja `rk4`

Funkcja rozwiązuje `y' = f(t,y)` na przedziale `[t0,t1]`. Zwraca stan końcowy i liczbę kroków. W filtrach średnią i kowariancję przekazuje się razem jako `[m; S(:)]`, bo pochodna `S` zależy od bieżącego `m`.

```matlab
n = ceil((t1 - t0)/hMax);
if n == 0
    return
end
h = (t1 - t0)/n;
```

Zaokrąglenie w górę sprawia, że krok nie przekracza `hMax`, a ostatni kończy się dokładnie w `t1`. Warunek `n == 0` obsługuje dwa rekordy z tym samym znacznikiem czasu.

## `tests/test_model.m`, funkcja `test_model`

Podstawowe testy uruchamia się z katalogu projektu:

```matlab
addpath('tests')
test_model
```

Test najdłuższej przerwy GPS wymaga ścieżki do pliku, np. `test_model('model/pos_vel_data.mat')`. Link do danych jest na s. 3 treści zadań.

- `x` to pierwszy rekord z `pos_vel_data.mat`. Służy tylko jako punkt testowy, nie jako `m0` filtru.
- `a` to przyspieszenie policzone z wysoką precyzją z innej postaci wzoru, ze zmienną `s = Z/r`. Dzięki temu test nie porównuje `rhs` z tym samym zapisem.
- `z0 = [x; S(:)]` ma 42 elementy: 6 składowych średniej i 36 elementów kowariancji.
- `ode45` i `ode113` same dobierają krok, więc są niezależnym odniesieniem dla RK4. W tym porównaniu nie ma korekcji pomiarami.
