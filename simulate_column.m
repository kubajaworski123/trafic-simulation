function [X, V] = simulate_column(t, xL, vL, n_cars, d0, gamma, mu, lambda, tau, min_gap)
% SIMULATE_COLUMN  Symulacja kolumny pojazdów jadących jeden za drugim.
% Każde auto reaguje tylko na auto bezpośrednio przed nim, więc liczymy
% je po kolei: auto nr 1 jedzie za liderem, auto nr 2 za autem nr 1 itd.
%
% Wejście:
%   t       - wektor chwil czasu [s] (stały krok, taki jak krok całkowania)
%   xL, vL  - położenie [m] i prędkość [m/s] lidera w chwilach t
%   n_cars  - liczba aut jadących za liderem
%   d0      - początkowy odstęp między kolejnymi autami [m]
%   gamma, mu, lambda, tau - parametry modelu (takie same dla wszystkich aut)
%   min_gap - próg zderzenia [m] (patrz heune_dde)
%
% Wyjście:
%   X, V    - macierze N x (n_cars+1): kolumna 1 to lider,
%             kolumna i+1 to auto nr i
%
% Założenie: do chwili tau (plus jeden krok) lider jedzie ze stałą prędkością.
% Wtedy historia każdego auta to jazda z prędkością poprzednika
% w odstępie d0 za nim.

    h = t(2) - t(1);
    N = length(t);

    % liczba próbek historii - musi sięgać co najmniej tau wstecz
    % (bierzemy z zapasem jednej próbki)
    m = floor(tau / h) + 2;

    X = zeros(N, n_cars + 1);
    V = zeros(N, n_cars + 1);
    X(:, 1) = xL(:);
    V(:, 1) = vL(:);

    for i = 2 : n_cars + 1
        % historia: jazda tuż za poprzednikiem, w odstępie d0, z jego prędkością
        x_hist = X(1:m, i-1) - d0;
        v_hist = V(1:m, i-1);

        % poprzednik (kolumna i-1) jest "liderem" dla auta i
        [X(:, i), V(:, i)] = heune_dde(h, X(:, i-1), V(:, i-1), x_hist, v_hist, ...
                                       gamma, mu, lambda, tau, min_gap);
    end
end
