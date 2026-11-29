% EXPERIMENT_BRAKING  Eksperyment 1: krótkotrwałe hamowanie lidera kolumny
% i powrót do prędkości początkowej. Badamy:
%   - przebieg bazowy (parametry równe 1),
%   - wpływ parametrów gamma, mu, lambda, tau (zmieniamy jeden naraz),
%   - wpływ siły hamowania (różne dv przy parametrach bazowych).
% Dla każdej serii oglądamy:
%   1) trajektorie x(t),
%   2) prędkości v(t),
%   3) spadek prędkości każdego auta,
%   4) najmniejszy odstęp każdego auta do poprzednika.
% Wykresy zapisywane są do folderu wyniki/eksperyment1.

clear; close all; clc;

%% Ustawienia

h = 0.01;            % krok całkowania [s]
T = 80;              % czas symulacji [s]
t = (0:h:T)';

n_cars = 8;          % liczba aut za liderem
v0 = 15;             % prędkość początkowa kolumny [m/s]
d0 = 25;             % początkowy odstęp między autami [m]
min_gap = 2;         % próg zderzenia: odstęp, przy którym uznajemy zderzenie [m]

% manewr lidera
t_start = 5;         % początek hamowania [s]
dv      = 6;         % o ile lider zwalnia [m/s]
b       = 3;         % opóźnienie przy hamowaniu [m/s^2]
a       = 1.5;       % przyspieszenie przy powrocie do v0 [m/s^2]
t_hold  = 2;         % czas jazdy z obniżoną prędkością [s]

% parametry bazowe modelu
gamma  = 1;
mu     = 1;
lambda = 1;
tau    = 1;

out_dir = fullfile('wyniki', 'eksperyment1');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end


%% Przebieg bazowy

[xL, vL] = leader_profile(t, v0, dv, b, a, t_start, t_hold, 0);
[X, V] = simulate_column(t, xL, vL, n_cars, d0, gamma, mu, lambda, tau, min_gap);
M = column_metrics(X, V, v0, min_gap);

fig = plot_column(t, X, V, v0, 'Przebieg bazowy (\gamma = \mu = \lambda = 1, \tau = 1 s)');
exportgraphics(fig, fullfile(out_dir, 'bazowy.png'), 'Resolution', 150);


%% Wpływ parametrów (zmieniamy jeden, pozostałe bazowe)

param_names  = {'gamma', 'mu', 'lambda', 'tau'};          % do nazw plików i tabel
param_labels = {'\gamma', '\mu', '\lambda', '\tau'};      % do wykresów
param_values = {[0.25 0.5 1 1.5 2], ...
                [0 0.5 1 1.5], ...
                [0.5 1 1.5 2], ...
                [0.4 0.7 1 1.3 1.6]};

for p = 1:length(param_names)
    vals = param_values{p};
    X_all = cell(1, length(vals));
    V_all = cell(1, length(vals));
    M_all = cell(1, length(vals));

    for j = 1:length(vals)
        par = [gamma, mu, lambda, tau];   % parametry bazowe
        par(p) = vals(j);                 % zmieniamy jeden parametr

        [X, V] = simulate_column(t, xL, vL, n_cars, d0, par(1), par(2), par(3), par(4), min_gap);
        X_all{j} = X;
        V_all{j} = V;
        M_all{j} = column_metrics(X, V, v0, min_gap);
    end

    [fig_x, fig_v, fig_m] = plots(t, X_all, V_all, M_all, param_labels{p}, vals, v0, min_gap);
    exportgraphics(fig_x, fullfile(out_dir, ['param_' param_names{p} '_trajektorie.png']), 'Resolution', 150);
    exportgraphics(fig_v, fullfile(out_dir, ['param_' param_names{p} '_predkosci.png']), 'Resolution', 150);
    exportgraphics(fig_m, fullfile(out_dir, ['param_' param_names{p} '_metryki.png']), 'Resolution', 150);
end


%% Wpływ siły hamowania: różne dv przy parametrach bazowych

dv_values = [3 6 9 12 15];
X_all = cell(1, length(dv_values));
V_all = cell(1, length(dv_values));
M_all = cell(1, length(dv_values));

for j = 1:length(dv_values)
    [xL_j, vL_j] = leader_profile(t, v0, dv_values(j), b, a, t_start, t_hold, 0);
    [X, V] = simulate_column(t, xL_j, vL_j, n_cars, d0, gamma, mu, lambda, tau, min_gap);
    X_all{j} = X;
    V_all{j} = V;
    M_all{j} = column_metrics(X, V, v0, min_gap);
end

[fig_x, fig_v, fig_m] = plots(t, X_all, V_all, M_all, '\Delta v', dv_values, v0, min_gap);
exportgraphics(fig_x, fullfile(out_dir, 'dv_trajektorie.png'), 'Resolution', 150);
exportgraphics(fig_v, fullfile(out_dir, 'dv_predkosci.png'), 'Resolution', 150);
exportgraphics(fig_m, fullfile(out_dir, 'dv_metryki.png'), 'Resolution', 150);


%% Funkcje pomocnicze

function fig = plot_column(t, X, V, v0, title_str)
% Wykresy jednego przebiegu:
%   1) trajektorie x(t),
%   2) trajektorie względem punktu jadącego cały czas z prędkością v0,
%      czyli x(t) - v0*t (lepiej widać, o ile auta "odstają" od jazdy
%      bez zaburzenia),
%   3) prędkości v(t).
    n_cars = size(X, 2) - 1;

    fig = figure('Position', [100 100 1000 1000]);
    tiledlayout(3, 1);

    nexttile;
    plot_cars(t, X);
    ylabel('x [m]');
    title(title_str);

    nexttile;
    plot_cars(t, X - v0 * t);
    ylabel('x - v_0 t [m]');

    nexttile;
    plot_cars(t, V);
    ylabel('v [m/s]');
    xlabel('t [s]');

    lgd = legend(car_names(n_cars));
    lgd.Layout.Tile = 'east';
end


function [fig_x, fig_v, fig_m] = plots(t, X_all, V_all, M_all, label, vals, v0, min_gap)
% Wyniki serii symulacji, w której zmieniamy jedną wielkość:
%   fig_x - trajektorie x(t) - v0*t, osobny wykres dla każdej wartości,
%   fig_v - prędkości v(t), osobny wykres dla każdej wartości,
%   fig_m - spadek prędkości i najmniejszy odstęp w funkcji numeru auta,
%           osobna linia dla każdej wartości.
    n_vals = length(vals);
    n_cars = size(X_all{1}, 2) - 1;

    % trajektorie
    fig_x = figure('Position', [100 100 1000 220 * n_vals]);
    tiledlayout(n_vals, 1);
    for j = 1:n_vals
        nexttile;
        X = X_all{j};
        plot_cars(t, X - v0 * t);
        title(sprintf('%s = %g', label, vals(j)));
        ylabel('x - v_0 t [m]');
        % Ograniczamy oś: przy niektórych parametrach auta rozpędzają się
        % do ogromnych prędkości i reszta wykresu byłaby nieczytelna.
        % Dół osi: ostatnie auto na starcie cofnięte o tyle,
        % o ile "odstaje" lider, z zapasem 50 m. Góra: lider na starcie + 50 m.
        leader_loss = -min(X(:, 1) - v0 * t);
        ylim([X(1, end) - leader_loss - 50, X(1, 1) + 50]);
    end
    xlabel('t [s]');
    lgd = legend(car_names(n_cars));
    lgd.Layout.Tile = 'east';

    % prędkości
    fig_v = figure('Position', [100 100 1000 220 * n_vals]);
    tiledlayout(n_vals, 1);
    for j = 1:n_vals
        nexttile;
        V = V_all{j};
        plot_cars(t, V);
        title(sprintf('%s = %g', label, vals(j)));
        ylabel('v [m/s]');
        % jak wyżej - ograniczamy oś
        ylim([0, 1.5 * max(V(:, 1))]);
    end
    xlabel('t [s]');
    lgd = legend(car_names(n_cars));
    lgd.Layout.Tile = 'east';

    % metryki
    fig_m = figure('Position', [100 100 1100 450]);
    tiledlayout(1, 2);

    nexttile;
    hold on;
    for j = 1:n_vals
        plot(1:n_cars, M_all{j}.speed_drop, '-o', 'LineWidth', 1.2);
    end
    title('spadek prędkości [m/s]');
    xlabel('numer auta');
    xticks(1:n_cars);
    grid on;

    nexttile;
    hold on;
    for j = 1:n_vals
        plot(1:n_cars, M_all{j}.gap_min, '-o', 'LineWidth', 1.2);
    end
    yline(min_gap, 'r--', 'próg zderzenia');
    title('najmniejszy odstęp do poprzednika [m]');
    xlabel('numer auta');
    xticks(1:n_cars);
    grid on;

    legend_text = cell(1, n_vals);
    for j = 1:n_vals
        legend_text{j} = sprintf('%s = %g', label, vals(j));
    end
    lgd = legend(legend_text);
    lgd.Layout.Tile = 'east';
end


function plot_cars(t, Y)
% Rysuje jedną wielkość (np. położenie lub prędkość) dla całej kolumny:
% lider linią przerywaną, auta kolorami od ciemnego (auto 1) do jasnego.
    n_cars = size(Y, 2) - 1;
    colors = parula(n_cars + 1);

    plot(t, Y(:, 1), 'k--', 'LineWidth', 1.5);
    hold on;
    for i = 1:n_cars
        plot(t, Y(:, i+1), 'Color', colors(i, :), 'LineWidth', 1.2);
    end
    grid on;
end


function names = car_names(n_cars)
% Podpisy do legendy: lider, auto 1, auto 2, ...
    names = cell(1, n_cars + 1);
    names{1} = 'lider';
    for i = 1:n_cars
        names{i+1} = sprintf('auto %d', i);
    end
end
