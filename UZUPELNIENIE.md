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
- `estimates.csv` — estymaty dla każdej pary follower–leader;
- `summary.csv` — średnia, mediana, odchylenie standardowe i IQR estymat;
- `parameter_distributions.png` — rozkłady estymowanych parametrów;
- `best_real_fit.png` — diagnostyka przyspieszenia dla najlepszego dopasowania w zbiorze.

## Metoda i interpretacja

Przyspieszenie jest obliczane z wygładzonych położeń (filtr Savitzky’ego–Golaya), a parametry są dobierane przez minimalizację odpornej funkcji straty Hubera. Opóźnione sygnały są interpolowane liniowo. Ograniczenia optymalizacji to `0 <= mu, lambda <= 3`, `0.0001 <= gamma <= 10000` i `0.05 s <= tau <= min(2.5 s, 35% długości pomiaru)`. Dla każdej pary wykorzystywane są różne punkty startowe optymalizacji.

Estymator minimalizuje błąd **przyspieszenia**, nie błąd położenia całej trajektorii. Wartości `AccelerationR2` i `AccelerationRMSE` opisują więc dopasowanie równania do przyspieszenia wyliczonego z wygładzonych danych. R² może być ujemne, jeśli model wypada gorzej niż stała średnia przyspieszenia. Flaga `AtParameterBoundary` ostrzega, że wynik leży blisko granicy przyjętego zakresu; taki wynik należy traktować jako słabo identyfikowalny, a nie jako wiarygodny typowy parametr.

Pochodne z pomiarów położenia są wrażliwe na szum i wygładzanie. Dlatego wyniki z rzeczywistych CSV należy interpretować łącznie z błędem dopasowania, flagą granicy oraz wykresem diagnostycznym. W szczególności małe R² lub wiele estymat granicznych oznaczają, że tych danych nie da się wiarygodnie opisać jednym zestawem parametrów albo potrzebna jest inna procedura filtracji/estymacji. Test syntetyczny weryfikuje odzyskiwanie parametrów w warunkach kontrolowanych, ale nie stanowi walidacji modelu dla rzeczywistego ruchu.
