# Uzupełnienie projektu: estymacja parametrów

Dodane pliki nie zmieniają dotychczasowej symulacji hamowania:

- `estimate_following_parameters.m` — estymacja `gamma`, `mu`, `lambda`, `tau` z pomiarów pozycji `xF(t)` i `xL(t)`;
- `run_synthetic_estimation_test.m` — test estymatora na ruchu wygenerowanym modelem dla znanych parametrów, bez szumu i z szumem pozycji;
- `analyze_zen_traffic_data.m` — analiza plików `Dane/car_01.csv`–`car_33.csv`;
- `run_all_estimation.m` — uruchamia oba etapy.

## Uruchomienie w MATLAB-ie

Ustaw katalog bieżący na katalog projektu i wykonaj:

```matlab
run_all_estimation
```

Można też uruchomić osobno `run_synthetic_estimation_test` albo `analyze_zen_traffic_data`.

Wyniki zostaną zapisane do `wyniki/estymacja/`:

- `synthetic_test.csv` i `synthetic_fit.png` — odzyskiwanie znanych parametrów dla dwóch poziomów szumu;
- `estimates.csv` — estymaty dla każdej pary follower–leader, w tym RMSE trajektorii i diagnostyka przyspieszenia;
- `summary.csv` — średnia, mediana, odchylenie standardowe i IQR estymat;
- `parameter_distributions.png` — rozkłady estymowanych parametrów;
- `best_real_fit.png` — porównanie trajektorii i diagnostyka przyspieszenia dla dopasowania o najmniejszym RMSE trajektorii.

## Metoda i interpretacja

Równanie modelu jest równaniem różniczkowym z opóźnieniem. Estymator rozwiązuje je numerycznie istniejącą funkcją `heune_dde.m`, metodą Heuna ze stałym krokiem równym około 1/5 kroku próbkowania danych. Lider i historia naśladowcy są interpolowane liniowo na tę siatkę. Historia początkowa naśladowcy pochodzi z wygładzonych pomiarów pozycji i prędkości i obejmuje maksymalne dopuszczalne opóźnienie. Parametry dobierane są przez `fminsearch` do minimalizacji odpornej funkcji straty Hubera dla różnicy między symulowanym a zmierzonym położeniem naśladowcy; w funkcji celu pomijany jest okres użyty jako historia początkowa.

Ograniczenia optymalizacji to `0 <= mu, lambda <= 3`, `0.0001 <= gamma <= 10000` i `max(0.05 s, 0.5 kroku próbkowania) <= tau <= min(2.5 s, 35% długości pomiaru)`. Dla każdej pary wykorzystywane są różne punkty startowe optymalizacji. `TrajectoryRMSE_m` opisuje błąd symulowanej pozycji po okresie rozruchowym. Test syntetyczny bada odzyskiwanie parametrów bez szumu i przy szumie pozycji `0.02 m`; zgłasza błąd, gdy średni względny błąd parametrów przekroczy 10% lub RMSE trajektorii przekroczy `0.1 m`.

Przyspieszenie jest nadal obliczane z wygładzonych położeń (filtr Savitzky’ego–Golaya), ale służy wyłącznie do diagnostyki: `AccelerationR2` i `AccelerationRMSE` opisują zgodność prawej strony równania z przyspieszeniem wyliczonym z pomiarów, a nie funkcję celu estymatora. `AccelerationR2` może być ujemne, jeśli model wypada gorzej niż stała średnia przyspieszenia. Flaga `AtParameterBoundary` ostrzega, że wynik leży blisko granicy przyjętego zakresu; taki wynik należy traktować jako słabo identyfikowalny, a nie jako wiarygodny typowy parametr.

Pomiary pozycji mogą zawierać szum, dlatego wyniki z rzeczywistych CSV należy interpretować łącznie z błędem dopasowania trajektorii i przyspieszenia, flagą granicy oraz wykresem diagnostycznym. Małe R² lub wiele estymat granicznych oznaczają, że tych danych nie da się wiarygodnie opisać jednym zestawem parametrów albo potrzebna jest inna procedura filtracji/estymacji. Test syntetyczny weryfikuje odzyskiwanie parametrów w warunkach kontrolowanych, ale nie stanowi walidacji modelu dla rzeczywistego ruchu.
