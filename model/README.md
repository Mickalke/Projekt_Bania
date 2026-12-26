# Zadanie 1 · wspólny model satelity

Przykłady uruchamia się z katalogu zawierającego `model/` i `tests/`. Obliczenia nie wymagają dodatkowych toolboxów. Kod `.m` nie zawiera komentarzy, a wyjaśnienia ważnych fragmentów są w `notatka_studencka.md`.

```matlab
addpath('model','tests');
test_model                         % bez pliku pomiarowego
p = parameters();
x0 = [7000;0;0;0;7;1];             % przykład, nie m0 filtru
[x1,n] = rk4(@(t,x) rhs(t,x,p),0,0.26,x0,p.hMax);
A = get_jacob(0.26,x1,p);
```

`n` wynosi 6. Do dodatkowego testu najdłuższej przerwy użyj `test_model('model/pos_vel_data.mat')`. Plik jest w repozytorium. Jeśli korzystasz z osobnej paczki bez danych, pobierz go z linku na s. 3 treści zadania i zapisz w katalogu `model/`.

## Umowa między modułami

- Czas w sekundach, stan kolumnowy `[X;Y;Z;Vx;Vy;Vz]` w km i km/s, układ ECEF. `rhs(t,x,p)` zwraca dryf bez losowań, oporu i ciągu. Działa też na macierzy 6 × N (punkty CKF w kolumnach). `get_jacob(t,x,p)` przyjmuje jeden stan i zwraca macierz 6 × 6. Obie funkcje można wywołać bez `p`; w pętli warto przekazywać gotowe parametry.
- `p.G` to macierz dyfuzji 6 × 3. W obu równaniach na pochodną kowariancji dodaj `p.G*p.G.'` raz, bez mnożenia przez krok. `p.C` wybiera położenie, `p.Sv` jest kowariancją pomiaru w km². Współczynniki `p.J2` i `p.J3` uwzględniają już znaki, parametr grawitacyjny i promień Ziemi.
- `rk4(f,t0,t1,z0,hMax)` całkuje od `t0` do `t1`, nie przez `t1` sekund. `hMax` jest opcjonalny, domyślnie 0,05 s. Dla tej samej chwili zwraca stan bez zmian. Przy różnych czasach rozkłada przedział na równe kroki. Dla filtrów `f` musi zwracać pochodną całego stanu rozszerzonego, a nie samą pochodną położenia i prędkości.

### Połączenie z predykcją zespołu

Poniższy fragment zakłada, że autor filtru przygotował `pred` o sygnaturze `[dm,dS] = pred(t,m,S,p)` według (17–18) lub (24–25). To schemat wywołania, nie gotowy filtr.

```matlab
z = rk4(@(t,z) joint(t,z,p,pred),t0,t1,[m;S(:)],p.hMax);
m = z(1:6);
S = reshape(z(7:end),6,6);

function dz = joint(t,z,p,pred)
    [dm,dS] = pred(t,z(1:6),reshape(z(7:end),6,6),p);
    dz = [dm;dS(:)];
end
```

W każdej z czterech faz RK4 obliczaj jakobian EKF lub punkty CKF na aktualnych `m` i `S`. Przy rozkładzie `S = L*L.'` użyj `chol(S,'lower')`. Korekcję wykonuje się poza RK4.

## Dane i sprawozdanie

`pos_vel_data.mat` zawiera oddzielne zmienne `t`, `y`, `v`, `s`. Dla `s=1` wszystkie prędkości w sprawdzonym pliku są zerowe. Nie traktuj ich jako prawdziwych prędkości do wzoru (27) bez wyjaśnienia z prowadzącym. Plik nie zawiera `m0` ani `S0`. Stany testowe nie określają inicjalizacji filtrów.

W `sprawozdanie/` plik `model.tex` kompiluje się przez pdfLaTeX. Tekst rozdziału jest w `rozdzial_model.tex`. Przy włączaniu go do wspólnego dokumentu przenieś definicje `\tytul` i `\blok` z preambuły albo zastąp je nagłówkami zespołu. Wymagane pakiety dla treści: `amsmath`, `amssymb`, `booktabs`.
